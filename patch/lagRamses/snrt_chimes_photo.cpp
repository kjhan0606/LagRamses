#include "snrt_chimes_spectrum.h"
#include "snrt_chimes_spectrum_internal.h"
#include "snrt_group_profile.h"
#include <cvode/cvode.h>
#include <cvode/cvode_ls.h>
#include <nvector/nvector_serial.h>
#include <sunlinsol/sunlinsol_spgmr.h>
#include <unordered_map>
#include <stdexcept>
#include <cstdio>
#include <limits>

extern "C" int snrt_chimes_fs_ready(void);
extern "C" int snrt_chimes_fs_grid(int,double *,double *,double *);
extern "C" int snrt_chimes_budget(const double *,double *,double *);

namespace {
constexpr int ns=157,ng=SNRT_GROUP_COUNT,K=128,nledger=8+2*ng;
constexpr int nphase=4,nphase_energy=ng*nphase,nphase_moment=6*nphase;
constexpr int ne=258;
constexpr double hydrogen_normalization_tolerance=1e-10;
using snrt_chimes_detail::Bank;
void require(bool ok){if(!ok)throw std::runtime_error("atomic photo integration failed");}
struct SecondaryTable {
  std::array<double,ne> energy{};
  std::array<double,14> xi{};
  std::array<std::array<double,84>,ne> grid{};
};
const SecondaryTable &secondary_table(){
  static thread_local SecondaryTable table;
  static thread_local bool loaded=false;
  if(!loaded){
    require(snrt_chimes_fs_ready());
    require(snrt_chimes_fs_grid(ne,table.energy.data(),table.xi.data(),table.grid[0].data())==0);
    for(int j=1;j<14;++j)require(table.xi[j]>table.xi[j-1]);
    for(int j=1;j<ne;++j)require(table.energy[j]>table.energy[j-1]);
    for(const auto &row:table.grid)for(double v:row)require(std::isfinite(v) && v>=0);
    loaded=true;
  }
  return table;
}
struct Term {int node,from,to,electrons,sample;double sigma,binding,excess;};
struct MolecularTerm {int node,from,to1,to2;double sigma,yield,heat;};
struct EnergyIndex {int index;double weight;};
struct Photo {
  double nh,cdt;
  double pumping=0;
  bool phases=false;
  const SecondaryTable *secondary=nullptr;
  std::vector<int> node;
  std::vector<double> initial,emitted;
  std::vector<int> source_slot;
  int source_count=0;

  int source_index(int k) const {
    return ns+static_cast<int>(node.size())+source_slot[k];
  }
  double source_radiation(int k,const double *state) const {
    return source_slot[k]<0 ? 0. : emitted[k]*std::max(0.,state[source_index(k)]);
  }
  int ledger_base() const {return ns+static_cast<int>(node.size())+source_count;}
  std::vector<double> dust_alpha,node_energy;
  std::vector<std::array<double,nphase>> phase_fraction;
  std::vector<std::array<double,3>> node_direction;
  std::vector<double> survival;
  std::vector<double> inverse_diagonal;
  std::vector<Term> terms;
  std::vector<MolecularTerm> molecular;
  std::vector<EnergyIndex> samples;
  std::vector<int> active_energy;
  std::vector<std::array<double,5>> fractions;
};
struct Solver {
  N_Vector y=nullptr,tol=nullptr,constraints=nullptr;
  SUNLinearSolver linear=nullptr;
  void *cv=nullptr;
  ~Solver(){
    if(cv)CVodeFree(&cv);
    if(linear)SUNLinSolFree(linear);
    if(y)N_VDestroy(y);
    if(tol)N_VDestroy(tol);
    if(constraints)N_VDestroy(constraints);
  }
};
struct PhotoSolverStats { long long steps=0,rhs=0,linear_iterations=0; };
thread_local PhotoSolverStats last_photo_solver_stats;
thread_local int photo_debug_rank=-1;
thread_local int photo_debug_cell=-1;
thread_local int photo_debug_thread=-1;
thread_local unsigned long long photo_debug_invocation=0;
#define PHOTO_CONTEXT_FORMAT " rank=%d cell=%d omp_thread=%d invocation=%llu"
#define PHOTO_CONTEXT_ARGS photo_debug_rank,photo_debug_cell,photo_debug_thread,photo_debug_invocation
// Same raw FS2010 interpolation/target limiter as the existing grey adapter.
// Samples retain six raw channels; averaging already-normalized fractions
// at the xi endpoints would introduce a different interpolation law.
void partition(Photo &p,const double *state){
  if(p.samples.empty())return;
  const auto &grid=*p.secondary;
  const double ion=std::max(0.,std::min(1.,state[2]));
  const double xi=std::max(grid.xi[0],std::min(grid.xi[13],ion));
  int ix=0;while(ix<12 && xi>grid.xi[ix+1])++ix;
  const double wx=(xi-grid.xi[ix])/(grid.xi[ix+1]-grid.xi[ix]);
  const double xr=std::max(1e-4,std::min(.999,ion)),he=.24/(4*.76);
  const double available[3]={std::min(1.,std::max(0.,state[1])/(1-xr)),
    std::min(1.,std::max(0.,state[4])/(he*(1-xr))),
    std::min(1.,std::max(0.,state[5])/(he*xr))};
  double by_energy[ne][6];
  // The FS grid is dense, but only the endpoints bracketed by this cell's
  // actual secondary-ionization samples enter the RHS. Keep the original
  // interpolation and normalization order for every sampled endpoint.
  for(int e:p.active_energy)for(int j=0;j<6;++j)
    by_energy[e][j]=(1-wx)*grid.grid[e][ix*6+j]+wx*grid.grid[e][(ix+1)*6+j];
  for(size_t k=0;k<p.samples.size();++k){
    const auto &s=p.samples[k];auto &f=p.fractions[k];double v[6],w[3];
    for(int j=0;j<6;++j)v[j]=std::max(0.,(1-s.weight)*by_energy[s.index][j]+s.weight*by_energy[s.index+1][j]);
    w[0]=v[3]*13.6;w[1]=v[4]*24.59;w[2]=v[5]*54.42;
    const double sum=w[0]+w[1]+w[2];f.fill(0);
    if(sum>0)for(int j=0;j<3;++j)f[j+1]=v[0]*w[j]/sum;
    const double total=v[1]+v[2]+f[1]+f[2]+f[3];require(total>0 && std::isfinite(total));
    for(int j=0;j<3;++j)f[j+1]=f[j+1]/total*available[j];
    f[4]=v[2]/total*available[0];f[0]=std::max(0.,1-f[1]-f[2]-f[3]-f[4]);
  }
}
int rhs(realtype,N_Vector y,N_Vector dy,void *context){
  try{
    auto &p=*static_cast<Photo*>(context);const int nn=p.node.size(),li=p.ledger_base();
    const double *v=N_VGetArrayPointer(y);double *out=N_VGetArrayPointer(dy);
    const int size=li+nledger+(p.phases?nphase_energy+nphase_moment:0);
    for(int j=0;j<size;++j)if(!std::isfinite(v[j]))return 1;
    std::fill(out,out+size,0.);partition(p,v);
    // Integrate accumulated optical depth, not the exponentially exhausted
    // fraction. d(tau)/ds = c*dt*opacity; survival=exp(-tau) cannot cross zero.
    // max is only for Newton trial tau; accepted negative states still reject.
    for(int k=0;k<nn;++k)p.survival[k]=std::exp(-std::max(0.,v[ns+k]));
    const double all_heat[5]={1,0,0,0,0};
    for(const auto &t:p.terms){
      // Positive trial rates for Newton iterations, not published clipping.
      const double opacity=p.cdt*t.sigma*std::max(0.,v[t.from]);
      const double factor=opacity*p.survival[t.node];
      const double rate=factor*p.initial[t.node]+opacity*p.source_radiation(t.node,v); // events per H over t/dt
      out[ns+t.node]+=opacity*p.nh;
      out[t.from]-=rate;out[t.to]+=rate;out[0]+=rate*t.electrons;
      const double *f=t.sample<0 ? all_heat : p.fractions[t.sample].data();
      const double power=rate*t.excess;
      for(int j=0;j<5;++j)out[li+j]+=power*f[j];
      const int from[3]={1,4,5},to[3]={2,5,6};
      const double threshold[3]={13.6,24.59,54.42};
      for(int j=0;j<3;++j){
        const double secondary=power*f[j+1]/threshold[j];
        out[from[j]]-=secondary;out[to[j]]+=secondary;out[0]+=secondary;
      }
      out[li+5]+=rate*t.binding;
      out[li+6]+=rate*(t.binding+t.excess);
      out[li+7]+=rate;
    }
    // Grain inventories are frozen within this photo step only and compete
    // with gas in the SAME accumulated optical depth and capture ledger.
    // alpha already includes grain mass density (cm^-1), not a cross section
    // per H. Normalize grain counters per H like the gas counters here.
    for(int k=0;k<nn;++k){
      const double loss=p.cdt*p.dust_alpha[k]*p.survival[k];
      const double rate=(loss*p.initial[k]+p.cdt*p.dust_alpha[k]*p.source_radiation(k,v))/p.nh;
      out[ns+k]+=p.cdt*p.dust_alpha[k];
      const int g=p.node[k]/K;
      out[li+8+g]+=rate*p.node_energy[k];out[li+8+ng+g]+=rate;
      if(p.phases)for(int s=0;s<nphase;++s){
        // Exact frozen-opacity share of this same CVODE dust capture, not
        // a group opacity ratio or an attribution of total gas+grain loss.
        const double power=rate*p.node_energy[k]*p.phase_fraction[k][s];
        out[li+nledger+s*ng+g]+=power;
        for(int axis=0;axis<3;++axis){
          const double direction=p.node_direction[k][axis];
          // All solver counters remain nonnegative, including anisotropic
          // absorption. Subtract the +/- integrals only after acceptance.
          const int m=li+nledger+nphase_energy+s*6+2*axis;
          out[m]+=power*std::max(0.,direction);
          out[m+1]+=power*std::max(0.,-direction);
        }
      }
    }
    for(const auto &t:p.molecular){
      const double opacity=p.cdt*t.sigma*std::max(0.,v[t.from]);
      const double factor=opacity*p.survival[t.node];
      const double captures=factor*p.initial[t.node]+opacity*p.source_radiation(t.node,v);
      const double events=captures*t.yield;
      out[ns+t.node]+=opacity*p.nh;
      out[t.from]-=events;out[t.to1]+=events;out[t.to2]+=events;
      const double power=captures*p.node_energy[t.node];
      // Native Draine-field pumping estimate, bounded by counted fluorescent
      // captures at 2 eV/pump. Density quenching is supplied by native CHIMES
      // critical-density tables, not invented in this spectral operator.
      const double pump=t.heat>0?std::min(events*2.7e-11/1.602176634e-12,
          captures*(1-t.yield)*2.)*p.pumping:0.;
      const double heat=events*t.heat+pump;
      out[li]+=heat;out[li+5]+=power-heat;
      out[li+6]+=power;out[li+7]+=captures;
    }
    // Track only source-populated, absorbing nodes. A unit dose is emitted
    // uniformly on the normalized clock; the same opacity depletes both
    // the incident beam and the photons emitted during the solve.
    for(int k=0;k<nn;++k)if(p.source_slot[k]>=0){
      const int j=p.source_index(k);
      out[j]=1.-out[ns+k]*std::max(0.,v[j]);
    }
    for(int j=0;j<size;++j)if(!std::isfinite(out[j]))return 1;
    return 0;
  }catch(...){return -1;}
}
// Resolve stiff destruction modes in the Krylov solve instead of leaving
// trace carriers to an unpreconditioned residual dominated by major ions.
// P = diag(1 + gamma*k_destroy) approximates I - gamma*J. Production,
// secondary-ionization and opacity cross derivatives remain in CVODE's
// matrix-free Jacobian; omitting them ONLY from P does not change the ODE.
int prec_setup(realtype,N_Vector y,N_Vector,booleantype,booleantype *current,
    realtype gamma,void *context){
  try{
    auto &p=*static_cast<Photo*>(context);
    const int nn=p.node.size(),size=p.ledger_base()+nledger+(p.phases?nphase_energy+nphase_moment:0);
    const double *v=N_VGetArrayPointer(y);
    p.inverse_diagonal.assign(size,1.);
    // Many reactions share a spectral node. Compute its trial attenuation
    // once, as in the RHS, instead of repeating exp() for every reaction.
    for(int k=0;k<nn;++k)p.survival[k]=std::exp(-std::max(0.,v[ns+k]));
    for(const auto &t:p.terms){
      p.inverse_diagonal[t.from]+=gamma*p.cdt*t.sigma*p.survival[t.node]*p.initial[t.node];
      if(p.source_slot[t.node]>=0){
        p.inverse_diagonal[t.from]+=gamma*p.cdt*t.sigma*p.source_radiation(t.node,v);
        p.inverse_diagonal[p.source_index(t.node)]+=gamma*p.cdt*t.sigma*p.nh*std::max(0.,v[t.from]);
      }
    }
    for(const auto &t:p.molecular){
      p.inverse_diagonal[t.from]+=gamma*p.cdt*t.sigma*p.survival[t.node]*p.initial[t.node]*t.yield;
      if(p.source_slot[t.node]>=0){
        p.inverse_diagonal[t.from]+=gamma*p.cdt*t.sigma*p.source_radiation(t.node,v)*t.yield;
        p.inverse_diagonal[p.source_index(t.node)]+=gamma*p.cdt*t.sigma*p.nh*std::max(0.,v[t.from]);
      }
    }
    for(int k=0;k<nn;++k)if(p.source_slot[k]>=0)
      p.inverse_diagonal[p.source_index(k)]+=gamma*p.cdt*p.dust_alpha[k];
    for(double &d:p.inverse_diagonal){
      if(!std::isfinite(d) || d<=0)return 1;
      d=1./d;
    }
    *current=SUNTRUE;return 0;
  }catch(...){return -1;}
}
int prec_solve(realtype,N_Vector,N_Vector,N_Vector r,N_Vector z,realtype,realtype,int,void *context){
  const auto &p=*static_cast<Photo*>(context);
  const double *in=N_VGetArrayPointer(r);double *out=N_VGetArrayPointer(z);
  for(size_t j=0;j<p.inverse_diagonal.size();++j)out[j]=in[j]*p.inverse_diagonal[j];
  return 0;
}

int advance_photo(Solver &solver,int size,double dt){
  // CVODE can either report a constraint failure or accept a step with
  // a negative trace abundance after its constraint correction. Recover
  // from the complete last valid state, including optical depths and
  // absorption counters, with a shorter step. No clipping or tolerance
  // relaxation is permitted.
  double *y=N_VGetArrayPointer(solver.y);
  double reached=0,accepted_time=0,retry_cap=0;
  std::vector<double> accepted(y,y+size);
  int retries=0;
  for(int steps=0;accepted_time<1. && steps<10000;++steps){
    const int result=CVode(solver.cv,1.,solver.y,&reached,CV_ONE_STEP);
    const bool constraint_failure=result==CV_CONSTR_FAIL;
    if(result!=CV_SUCCESS && result!=CV_TSTOP_RETURN && !constraint_failure){
      std::fprintf(stderr,"CHIMES photo CVODE failure flag=%d step=%d t=%.17g dt=%.17g\n",result,steps,accepted_time,dt);
      return 4;
    }
    bool negative=false;
    if(!constraint_failure){
      for(int j=0;j<size;++j){
        if(!std::isfinite(y[j]))return 51;
        negative=negative || y[j]<0;
      }
    }
    if(constraint_failure || negative){
      double step=reached-accepted_time;
      if(constraint_failure){
        // A failed CVode call need not return a new accepted time. Use
        // its attempted internal step, bounded by the previous success
        // and by any cap already imposed at this rollback point.
        realtype current=0,last=0;
        step=0;
        if(CVodeGetCurrentStep(solver.cv,&current)==CV_SUCCESS && std::isfinite(current) && current>0)
          step=current;
        if(CVodeGetLastStep(solver.cv,&last)==CV_SUCCESS && std::isfinite(last) && last>0)
          step=step>0 ? std::min(step,double(last)) : double(last);
      }
      if(retry_cap>0)step=step>0 ? std::min(step,retry_cap) : retry_cap;
      const double half=.5*std::min(step,1.-accepted_time);
      if(++retries>64 || !(half>0) || accepted_time+half==accepted_time){
        if(constraint_failure){
          std::fprintf(stderr,"CHIMES photo constraint recovery exhausted t=%.17g step=%d retry=%d dt=%.17g\n",
                       accepted_time,steps,retries,dt);
          return 4;
        }
        const int j=std::min_element(y,y+size)-y;
        std::fprintf(stderr,"CHIMES photo negative recovery index=%d value=%.17g previous=%.17g t=%.17g reached=%.17g retry=%d step=%d dt=%.17g\n",
                     j,y[j],accepted[j],accepted_time,reached,retries,steps,dt);
        return 51;
      }
      std::copy(accepted.begin(),accepted.end(),y);
      require(CVodeReInit(solver.cv,accepted_time,solver.y)==0);
      require(CVodeSetStopTime(solver.cv,1.)==0);
      require(CVodeSetInitStep(solver.cv,half)==0 && CVodeSetMaxStep(solver.cv,half)==0);
      retry_cap=half;
      continue;
    }
    if(!(reached>accepted_time) || reached>1.)return 4;
    accepted_time=reached;std::copy(y,y+size,accepted.begin());
    // Restore ordinary adaptive stepping after a successful recovery.
    require(CVodeSetMaxStep(solver.cv,0.)==0);
    retry_cap=0;
  }
  if(accepted_time!=1.){
    std::fprintf(stderr,"CHIMES photo work limit t=%.17g retries=%d dt=%.17g\n",accepted_time,retries,dt);
    return 4;
  }
  return 0;
}
}

extern "C" void snrt_chimes_photo_debug_context(int rank,int cell,int thread) {
  photo_debug_rank=rank;
  photo_debug_cell=cell;
  photo_debug_thread=thread;
  if(rank>=0 && cell>=0)++photo_debug_invocation;
}

extern "C" void snrt_chimes_photo_solver_stats(long long out[3]) {
  if(!out)return;
  out[0]=last_photo_solver_stats.steps;
  out[1]=last_photo_solver_stats.rhs;
  out[2]=last_photo_solver_stats.linear_iterations;
  last_photo_solver_stats={};
}

static int photo_step(void *handle,int nd,double nh,double dt,double chat,const double *dust_alpha,
    const snrt_chimes_detail::MoleculeBank *molecules,const double *shield,double pumping,
    const double *old,const double *number,const double *energy,double *next,
    double *next_number,double *next_energy,double *ledger,
    double *grain_number=nullptr,double *grain_energy=nullptr,
    const double *phase_alpha=nullptr,const double *directions=nullptr,
    double *phase_energy=nullptr,double *phase_moment=nullptr,
    const double *emitted_number=nullptr,const double *emitted_energy=nullptr,const double *weights=nullptr){
  last_photo_solver_stats={};
  if(!handle || nd<1 || nd>720 || !old || !number || !energy || !next || !next_number || !next_energy || !ledger)return 1;
  const bool phases=phase_alpha || directions || phase_energy || phase_moment;
  if(phases && (!dust_alpha || !phase_alpha || !directions || !phase_energy || !phase_moment))return 1;
  const bool source=emitted_number || emitted_energy || weights;
  if(source && (!emitted_number || !emitted_energy || !weights || phases))return 1;
  auto reject=[](const char *reason,int index,double a,double b=0.,double c=0.){
    std::fprintf(stderr,"CHIMES PHOTO INPUT REJECT reason=%s index=%d values=%.17g,%.17g,%.17g\n",
        reason,index,a,b,c);
    return 2;
  };
  if(!std::isfinite(nh) || nh<=0 || !std::isfinite(dt) || dt<0 || !std::isfinite(chat) || chat<=0 || chat>2.99792458e10)
    return reject("controls",-1,nh,dt,chat);
  const auto &b=*static_cast<const Bank*>(handle);
  double nuclei[11],charge;
  const int budget_status=snrt_chimes_budget(old,nuclei,&charge);
  if(budget_status || std::abs(nuclei[0]-1)>hydrogen_normalization_tolerance)
    return reject("initial_chemistry_budget",budget_status,nuclei[0],charge,std::abs(nuclei[0]-1));
  // A fixed external solid charge is allowed: preserve the incoming gas
  // charge, do not reinterpret it as a new electron reservoir.
  try{
    Photo p;p.nh=nh;p.cdt=chat*dt;p.pumping=pumping;p.phases=phases;require(std::isfinite(p.cdt));
    if(!std::isfinite(pumping) || pumping<0 || pumping>1)return reject("pumping",-1,pumping);
    if(dust_alpha)for(int j=0;j<ng*K;++j)
      if(!std::isfinite(dust_alpha[j]) || dust_alpha[j]<0)return reject("dust_alpha",j,dust_alpha[j]);
    if(phases){
      for(int node=0;node<ng*K;++node){
        double sum=0;
        for(int s=0;s<nphase;++s){
          const double alpha=phase_alpha[s*ng*K+node];
          if(!std::isfinite(alpha) || alpha<0)return reject("phase_alpha",s*ng*K+node,alpha);
          sum+=alpha;
        }
        // No absolute floor: even a small opacity must have a real phase
        // owner. In particular total alpha=0 requires every phase alpha=0.
        if(!std::isfinite(sum) || std::abs(sum-dust_alpha[node])>
            1e-12*std::max(sum,dust_alpha[node]))
          return reject("phase_alpha_sum",node,sum,dust_alpha[node],sum-dust_alpha[node]);
      }
      for(int d=0;d<nd;++d){
        double norm=0;
        for(int axis=0;axis<3;++axis){
          const double v=directions[3*d+axis];
          if(!std::isfinite(v))return reject("direction_nonfinite",d,v);
          norm+=v*v;
        }
        if(!std::isfinite(norm) || std::abs(norm-1.)>1e-10)return reject("direction_norm",d,norm);
      }
    }
    if(molecules && (!shield || !std::isfinite(shield[0]) || !std::isfinite(shield[1]) ||
        shield[0]<0 || shield[0]>1 || shield[1]<0 || shield[1]>1))
      return reject("molecular_shield",-1,shield?shield[0]:NAN,shield?shield[1]:NAN);
    // Delay the large ray workspace until a validated nonzero ray needs it.
    // Zero-light cells still undergo all input/opacity/phase validation.
    std::vector<double> rays,initial(ng*K,0);
    double initial_energy=0;
    for(int g=0;g<ng;++g)for(int d=0;d<nd;++d){
      const size_t i=size_t(g)*nd+d;const double n=number[i],e=energy[i];
      if(!std::isfinite(n) || !std::isfinite(e) || n<0 || e<0 || (n==0 && e!=0))
        return reject("ray_moment",int(i),n,e);
      initial_energy+=e;
      if(n==0)continue;
      // A paired subnormal N/E has no reliable quotient: independent FP64
      // underflow can move its apparent mean outside the configured group.
      // It is below normal precision, so leave the input/output moments
      // bitwise unchanged and omit only its spectral reconstruction.
      if(n<std::numeric_limits<double>::min() && e<std::numeric_limits<double>::min())continue;
      const double mean=e/n;std::array<double,K> weights;
      // Only FP64-sized endpoint roundoff, not the transport's FP32 margin.
      // N/E themselves are never projected; debit the actual absorbed nodes.
      if(mean<b.grids[g].e.front()*(1-2e-13) || mean>b.grids[g].e.back()*(1+2e-13) ||
         !b.grids[g].reconstruct(mean,weights)){
        std::fprintf(stderr,"CHIMES PHOTO INPUT REJECT reason=ray_mean_energy group=%d ray=%d "
            "N=%.17g E=%.17g mean=%.17g support=[%.17g,%.17g]\n",
            g+1,d+1,n,e,mean,b.grids[g].e.front(),b.grids[g].e.back());
        return 2;
      }
      if(rays.empty())rays.resize(size_t(ng)*nd*K,0);
      for(int j=0;j<K;++j){const double q=n*weights[j];rays[i*K+j]=q;initial[g*K+j]+=q;}
    }
    std::array<double,ng*K> emitted_nodes{};
    double source_weight=1.;
    if(source){
      source_weight=0.;
      for(int d=0;d<nd;++d){
        if(!std::isfinite(weights[d]) || weights[d]<=0.)return reject("emission_weight",d,weights[d]);
        source_weight+=weights[d];
      }
      if(!std::isfinite(source_weight) || std::abs(source_weight-1.)>1e-12)
        return reject("emission_weight_sum",-1,source_weight);
      for(int g=0;g<ng;++g){
        const double n=emitted_number[g],e=emitted_energy[g];
        if(!std::isfinite(n) || !std::isfinite(e) || n<0 || e<0 || (n==0 && e!=0) || (dt==0 && n!=0))
          return reject("emission_moment",g,n,e);
        initial_energy+=e;
        if(n==0 || (n<std::numeric_limits<double>::min() && e<std::numeric_limits<double>::min()))continue;
        const double mean=e/n;std::array<double,K> spectrum;
        if(mean<b.grids[g].e.front()*(1-2e-13) || mean>b.grids[g].e.back()*(1+2e-13) ||
           !b.grids[g].reconstruct(mean,spectrum))
          return reject("emission_mean_energy",g,n,e,mean);
        for(int j=0;j<K;++j)emitted_nodes[g*K+j]=n*spectrum[j];
      }
    }
    require(std::isfinite(initial_energy));
    auto identity=[&](){
      std::copy(old,old+ns,next);std::copy(number,number+nd*ng,next_number);
      std::copy(energy,energy+nd*ng,next_energy);std::fill(ledger,ledger+10,0.);
      if(source)for(int g=0;g<ng;++g)for(int d=0;d<nd;++d){
        const int i=g*nd+d;const double fraction=weights[d]/source_weight;
        next_number[i]+=fraction*emitted_number[g];
        next_energy[i]+=fraction*emitted_energy[g];
      }
      if(grain_number)std::fill(grain_number,grain_number+ng,0.);
      if(grain_energy)std::fill(grain_energy,grain_energy+ng,0.);
      if(phases){
        std::fill(phase_energy,phase_energy+nphase_energy,0.);
        std::fill(phase_moment,phase_moment+3*nphase,0.);
      }
    };
    if(dt==0 || initial_energy==0){identity();return 0;}
    p.secondary=&secondary_table();
    const auto &fs=*p.secondary;
    std::unordered_map<double,int> sample_index;
    for(int node=0;node<ng*K;++node){
      if(initial[node]==0 && emitted_nodes[node]==0)continue;
      const int active=p.node.size();bool present=false;
      for(size_t shell=0;shell<b.shell.size();++shell){
        const double sigma=b.sigma[shell*ng*K+node];if(sigma==0)continue;
        const int r=b.shell[shell];const int *map=b.reaction.data()+r*5;
        const double excess=std::max(0.,b.energy[node]-b.binding[shell]);
        int sample=-1;
        if(excess>=10){
          auto found=sample_index.find(excess);
          if(found!=sample_index.end())sample=found->second;
          else{
            sample=p.samples.size();
            const double ev=std::max(fs.energy.front(),std::min(fs.energy.back(),excess));
            const int index=std::min(ne-2,int(std::upper_bound(fs.energy.begin(),fs.energy.end(),ev)-fs.energy.begin())-1);
            p.samples.push_back({index,(ev-fs.energy[index])/(fs.energy[index+1]-fs.energy[index])});
            sample_index.emplace(excess,sample);
          }
        }
        p.terms.push_back({active,map[2],map[3],map[4],sample,sigma,b.binding[shell],excess});present=true;
      }
      const double alpha=dust_alpha?dust_alpha[node]:0.;
      if(molecules)for(int r=0;r<32;++r){
        const int offset=r*ng*K+node;
        const double ab=molecules->absorption[offset],di=molecules->dissociation[offset];
        const double attenuation=r<30?1.:shield[r-30];
        if(ab==0 || attenuation==0)continue;
        const int *map=molecules->reaction.data()+3*r;
        const double heat=r==30?6.4e-13/1.602176634e-12:0.;
        require(heat<=b.energy[node]);
        p.molecular.push_back({active,map[0],map[1],map[2],ab*attenuation,di/ab,heat});
        present=true;
      }
      if(present || alpha>0){
        p.node.push_back(node);p.initial.push_back(initial[node]);
        p.emitted.push_back(emitted_nodes[node]);
        p.source_slot.push_back(emitted_nodes[node]>0 ? p.source_count++ : -1);
        p.dust_alpha.push_back(alpha);p.node_energy.push_back(b.energy[node]);
        if(phases){
          std::array<double,nphase> fraction{};
          if(alpha>0)for(int s=0;s<nphase;++s)fraction[s]=phase_alpha[s*ng*K+node]/alpha;
          std::array<double,3> direction{};
          // At fixed node all rays see the same scalar gas+grain opacity,
          // so their INITIAL angular fractions remain exact throughout the
          // solve, even as gas chemistry and competitive opacity evolve.
          for(int d=0;d<nd;++d){
            const double weight=rays[(size_t(node/K)*nd+d)*K+node%K]/initial[node];
            for(int axis=0;axis<3;++axis)direction[axis]+=weight*directions[3*d+axis];
          }
          p.phase_fraction.push_back(fraction);p.node_direction.push_back(direction);
        }
      }
    }
    if(p.node.empty()){identity();return 0;}
    std::array<bool,ne> used_energy{};
    for(const auto &s:p.samples){used_energy[s.index]=true;used_energy[s.index+1]=true;}
    for(int e=0;e<ne;++e)if(used_energy[e])p.active_energy.push_back(e);
    p.fractions.resize(p.samples.size());
    const int nn=p.node.size(),li=p.ledger_base(),size=li+nledger+(phases?nphase_energy+nphase_moment:0);
    p.survival.resize(nn);
    Solver solver;solver.y=N_VNew_Serial(size);solver.tol=N_VNew_Serial(size);solver.constraints=N_VNew_Serial(size);
    require(solver.y && solver.tol && solver.constraints);
    double *y=N_VGetArrayPointer(solver.y),*tol=N_VGetArrayPointer(solver.tol);
    std::copy(old,old+ns,y);std::fill(y+ns,y+size,0.);
    std::fill(tol,tol+ns,1e-16);std::fill(tol+ns,tol+li,1e-14);
    // A single absolute abundance tolerance does not resolve trace metals
    // freshly returned by stars (e.g. S/H ~ 1e-14). Scale each carrier to
    // its limiting nuclear inventory, using the receiver's own stoichiometry.
    // This tightens solver accuracy, not the unchanged acceptance budgets.
    static const auto composition=[](){
      std::array<std::array<double,11>,ns> result{};
      for(int s=0;s<ns;++s){
        double unit[ns]={},q;unit[s]=1.;
        require(snrt_chimes_budget(unit,result[s].data(),&q)==0);
      }
      return result;
    }();
    for(int s=0;s<ns;++s)for(int e=0;e<11;++e)if(composition[s][e]>0)
      tol[s]=std::min(tol[s],std::max(1e-32,1e-12*nuclei[e]/composition[s][e]));
    const double scale=initial_energy/nh;
    // These ledgers are per-H quantities and can be far below 1e-30 in
    // optically thin cells. A fixed 1e-30 absolute tolerance can exceed the
    // entire absorbed signal, defeating both the requested relative tolerance
    // and the independently enforced photon/energy closure below.
    const double atol_floor=std::numeric_limits<double>::min();
    std::fill(tol+li,tol+size,std::max(atol_floor,scale*1e-14));
    tol[li+7]=std::max(atol_floor,scale/b.grids.back().e.back()*1e-14);
    std::fill(tol+li+8+ng,tol+li+nledger,tol[li+7]);
    N_VConst(1.,solver.constraints); // nonnegative accepted species/tau/counters
    solver.cv=CVodeCreate(CV_BDF);require(solver.cv);
    require(CVodeInit(solver.cv,rhs,0.,solver.y)==0 && CVodeSetUserData(solver.cv,&p)==0);
    require(CVodeSetConstraints(solver.cv,solver.constraints)==0);
    require(CVodeSetMaxNumSteps(solver.cv,10000)==0);
    // Keep the requested endpoint; never interpolate backwards from a
    // later step with a different gas/grain capture budget.
    require(CVodeSetStopTime(solver.cv,1.)==0);
    solver.linear=SUNLinSol_SPGMR(solver.y,PREC_LEFT,30);require(solver.linear);
    require(CVodeSetLinearSolver(solver.cv,solver.linear,nullptr)==0);
    require(CVodeSetPreconditioner(solver.cv,prec_setup,prec_solve)==0);
    double new_nuclei[11],new_charge;
    for(int attempt=0;attempt<2;++attempt){
      // A successful photo step must itself be admissible as the next
      // step's input. Repeat the entire coupled solve with tighter error
      // control on hydrogen drift, keeping species and capture ledgers
      // together. Never renormalize the published chemistry in isolation.
      if(attempt==1){
        std::copy(old,old+ns,y);std::fill(y+ns,y+size,0.);
        for(int j=0;j<size;++j)tol[j]=std::max(atol_floor,1e-2*tol[j]);
        require(CVodeReInit(solver.cv,0.,solver.y)==0);
        require(CVodeSetInitStep(solver.cv,0.)==0 && CVodeSetMaxStep(solver.cv,0.)==0);
        require(CVodeSetStopTime(solver.cv,1.)==0);
      }
      require(CVodeSVtolerances(solver.cv,attempt==0 ? 1e-10 : 1e-12,solver.tol)==0);
      const int status=advance_photo(solver,size,dt);
      if(status!=0){
        // A terminal live-cell rejection needs an exact, local replay
        // input. Record it only on failure, with no public asset payloads.
        if(photo_debug_rank>=0 && photo_debug_cell>=0){
          char name[160];
          std::snprintf(name,sizeof(name),"chimes-photo-failure-r%d-c%d-t%d-i%llu.hex",
                        PHOTO_CONTEXT_ARGS);
          if(FILE *file=std::fopen(name,"wx")){
            std::fprintf(file,"photo_failure_v1 nd=%d status=%d molecular=%d source=%d phases=%d\n",
                         nd,status,int(molecules!=nullptr),int(source),int(phases));
            auto write_values=[&](const char *label,const double *values,size_t count){
              if(!values)return;
              std::fprintf(file,"%s %zu\n",label,count);
              for(size_t j=0;j<count;++j)std::fprintf(file,"%a\n",values[j]);
            };
            const double controls[]={nh,dt,chat,pumping};
            write_values("controls",controls,4);
            write_values("species",old,ns);
            write_values("number",number,size_t(ng)*nd);
            write_values("energy",energy,size_t(ng)*nd);
            write_values("dust_alpha",dust_alpha,ng*K);
            write_values("shield",shield,2);
            write_values("emitted_number",emitted_number,ng);
            write_values("emitted_energy",emitted_energy,ng);
            write_values("weights",weights,nd);
            write_values("phase_alpha",phase_alpha,nphase*ng*K);
            write_values("directions",directions,3*nd);
            std::fclose(file);
            std::fprintf(stderr,"CHIMES photo failure replay input: %s\n",name);
          }
        }
        return status;
      }
      long int steps=0,evals=0,linear_iterations=0;
      if(CVodeGetNumSteps(solver.cv,&steps)==CV_SUCCESS &&
         CVodeGetNumRhsEvals(solver.cv,&evals)==CV_SUCCESS &&
         CVodeGetNumLinIters(solver.cv,&linear_iterations)==CV_SUCCESS){
        last_photo_solver_stats.steps+=steps;
        last_photo_solver_stats.rhs+=evals;
        last_photo_solver_stats.linear_iterations+=linear_iterations;
      }
      if(snrt_chimes_budget(y,new_nuclei,&new_charge))return 5;
      if(std::abs(new_nuclei[0]-1.)<=hydrogen_normalization_tolerance)break;
      if(attempt==1){
        std::fprintf(stderr,"CHIMES photo hydrogen normalization rejection initial=%.17g final=%.17g nh=%.17g dt=%.17g\n",
                     nuclei[0],new_nuclei[0],nh,dt);
        return 6;
      }
    }
    for(int e=0;e<11;++e)if(std::abs(new_nuclei[e]-nuclei[e])>1e-8*std::max(nuclei[e],1e-20)){
      std::fprintf(stderr,"CHIMES photo nuclear budget rejection element=%d initial=%.17g final=%.17g nh=%.17g dt=%.17g\n",e,nuclei[e],new_nuclei[e],nh,dt);return 6;
    }
    if(std::abs(new_charge-charge)>1e-8){
      std::fprintf(stderr,"CHIMES photo charge budget rejection initial=%.17g final=%.17g\n",charge,new_charge);return 6;
    }
    std::vector<double> survival(ng*K,1),out_n(number,number+ng*nd),out_e(energy,energy+ng*nd);
    std::array<double,ng*K> source_survival;
    source_survival.fill(1.);
    for(int k=0;k<nn;++k){
      survival[p.node[k]]=std::exp(-y[ns+k]);
      if(p.source_slot[k]>=0){
        const double remaining=y[p.source_index(k)];
        if(!std::isfinite(remaining) || remaining<0. || remaining>1.+1e-12)
          return reject("emission_survival",p.node[k],remaining);
        // Allow only roundoff at the exactly transparent endpoint.
        source_survival[p.node[k]]=std::min(1.,remaining);
      }
    }
    double absorbed_n=0,absorbed_e=0;
    for(int g=0;g<ng;++g)for(int d=0;d<nd;++d){
      const int i=g*nd+d;double total_n=0,total_e=0,survive_n=0,survive_e=0;
      bool changed=false;
      for(int j=0;j<K;++j){
        const double q=rays.empty()?0.:rays[i*K+j],s=survival[g*K+j],ev=b.energy[g*K+j];
        total_n+=q;total_e+=q*ev;survive_n+=q*s;survive_e+=q*s*ev;
        changed=changed || (q>0 && s<1);
      }
      // Recover the surviving population directly. Subtracting a rounded
      // almost-total capture from N can produce negative exhausted rays.
      // Ratios retain exact incoming N/E normalization of the reconstruction;
      // this is not clipping, and zero-opacity rays remain bitwise unchanged.
      if(changed){out_n[i]=number[i]*(survive_n/total_n);out_e[i]=energy[i]*(survive_e/total_e);}
      absorbed_n+=number[i]-out_n[i];absorbed_e+=energy[i]-out_e[i];
      if(!std::isfinite(out_n[i]) || !std::isfinite(out_e[i]) || out_n[i]<0 || out_e[i]<0)return 53;
    }
    if(source)for(int g=0;g<ng;++g){
      double total_n=0.,total_e=0.,surviving_n=0.,surviving_e=0.;
      for(int j=0;j<K;++j){
        const int k=g*K+j;
        const double q=emitted_nodes[k],e=q*b.energy[k],remaining=source_survival[k];
        total_n+=q;total_e+=e;
        surviving_n+=q*remaining;surviving_e+=e*remaining;
      }
      // Retain the caller's original N/E normalization, just like incident rays.
      const double n=emitted_number[g]*(total_n>0 ? surviving_n/total_n : 1.);
      const double e=emitted_energy[g]*(total_e>0 ? surviving_e/total_e : 1.);
      absorbed_n+=emitted_number[g]-n;
      absorbed_e+=emitted_energy[g]-e;
      for(int d=0;d<nd;++d){
        const int i=g*nd+d;const double fraction=weights[d]/source_weight;
        out_n[i]+=fraction*n;
        out_e[i]+=fraction*e;
        if(!std::isfinite(out_n[i]) || !std::isfinite(out_e[i]))return 53;
      }
    }
    std::array<double,10> budget{};
    std::array<double,ng> dust_n{},dust_e{};
    for(int j=0;j<8;++j)budget[j]=y[li+j]*nh;
    for(int g=0;g<ng;++g){
      dust_e[g]=y[li+8+g]*nh;dust_n[g]=y[li+8+ng+g]*nh;
      budget[8]+=dust_e[g];budget[9]+=dust_n[g];
      // Each grain receiver gets its actual band energy, never a fixed
      // representative energy times N. Reject counter drift before publish.
      const double lo=b.grids[g].e.front(),hi=b.grids[g].e.back();
      if(dust_e[g]<lo*dust_n[g]-1e-8*std::max(initial_energy,1e-30) ||
         dust_e[g]>hi*dust_n[g]+1e-8*std::max(initial_energy,1e-30)){
        std::fprintf(stderr,"CHIMES PHOTO BUDGET REJECT reason=grain_band" PHOTO_CONTEXT_FORMAT
            " group=%d energy=%.17g photons=%.17g support=[%.17g,%.17g] initial_energy=%.17g\n",
            PHOTO_CONTEXT_ARGS,g,dust_e[g],dust_n[g],lo,hi,initial_energy);return 7;
      }
    }
    const double e_scale=std::max(initial_energy,1e-30);
    double n_scale=0;for(int i=0;i<ng*nd;++i)n_scale+=number[i];
    if(source)for(int g=0;g<ng;++g)n_scale+=emitted_number[g];
    const double photon_residual=absorbed_n-budget[7]-budget[9];
    const double energy_residual=absorbed_e-budget[6]-budget[8];
    if(std::abs(photon_residual)>1e-7*std::max(n_scale,1e-30) ||
       std::abs(energy_residual)>1e-7*e_scale){
      double node_absorbed_n=0,node_absorbed_e=0,tau_min=std::numeric_limits<double>::infinity(),tau_max=0;
      for(int k=0;k<nn;++k){
        const double tau=y[ns+k],captured=-std::expm1(-tau);
        tau_min=std::min(tau_min,tau);tau_max=std::max(tau_max,tau);
        node_absorbed_n+=p.initial[k]*captured;
        const double source_capture=p.emitted[k]*(1.-source_survival[p.node[k]]);
        node_absorbed_n+=source_capture;
        node_absorbed_e+=(p.initial[k]*captured+source_capture)*b.energy[p.node[k]];
      }
      double reconstructed_n=0,reconstructed_e=0;
      for(size_t i=0;i<rays.size();++i){
        reconstructed_n+=rays[i];
        reconstructed_e+=rays[i]*b.energy[i%K+(i/(K*nd))*K];
      }
      double input_n=0,input_e=0;
      for(int i=0;i<ng*nd;++i){input_n+=number[i];input_e+=energy[i];}
      if(source)for(int g=0;g<ng;++g){input_n+=emitted_number[g];input_e+=emitted_energy[g];}
      const double n_allowance=1e-7*std::max(n_scale,1e-30),e_allowance=1e-7*e_scale;
      std::fprintf(stderr,"CHIMES PHOTO BUDGET REJECT reason=absorbed_vs_receivers" PHOTO_CONTEXT_FORMAT
          " phases=%d active_nodes=%d nh=%.17g dt=%.17g chat=%.17g tau=[%.17g,%.17g] dN=%.17g Nallow=%.17g Nratio=%.17g dE=%.17g Eallow=%.17g Eratio=%.17g absorbedN=%.17g gasN=%.17g dustN=%.17g nodeRemovedN=%.17g absorbedE=%.17g gasE=%.17g dustE=%.17g nodeRemovedE=%.17g reconstructedN=%.17g inputN=%.17g reconstructedE=%.17g inputE=%.17g solver_steps=%lld solver_rhs=%lld solver_liniters=%lld\n",
          PHOTO_CONTEXT_ARGS,int(phases),nn,nh,dt,chat,tau_min,tau_max,photon_residual,n_allowance,
          photon_residual/n_allowance,energy_residual,e_allowance,energy_residual/e_allowance,
          absorbed_n,budget[7],budget[9],node_absorbed_n,absorbed_e,budget[6],budget[8],node_absorbed_e,
          reconstructed_n,input_n,reconstructed_e,input_e,last_photo_solver_stats.steps,
          last_photo_solver_stats.rhs,last_photo_solver_stats.linear_iterations);return 7;
    }
    double accounted=0;for(int j=0;j<6;++j)accounted+=budget[j];
    if(std::abs(accounted-budget[6])>1e-8*e_scale){
      std::fprintf(stderr,"CHIMES PHOTO BUDGET REJECT reason=gas_absorption_partition" PHOTO_CONTEXT_FORMAT
          " channel_sum=%.17g absorbed_gas_total=%.17g residual=%.17g Escale=%.17g\n",
          PHOTO_CONTEXT_ARGS,accounted,budget[6],accounted-budget[6],e_scale);return 7;
    }
    std::array<double,nphase_energy> phase_e{};
    std::array<double,3*nphase> phase_p{};
    if(phases){
      double total=0;
      for(int g=0;g<ng;++g){
        double sum=0;
        for(int s=0;s<nphase;++s){
          const int i=s*ng+g;
          phase_e[i]=y[li+nledger+i]*nh;
          if(!std::isfinite(phase_e[i]) || phase_e[i]<0){
            std::fprintf(stderr,"CHIMES PHOTO BUDGET REJECT reason=phase_energy_nonpositive" PHOTO_CONTEXT_FORMAT
                " phase=%d group=%d value=%.17g\n",PHOTO_CONTEXT_ARGS,s,g,phase_e[i]);return 7;
          }
          sum+=phase_e[i];
        }
        if(!std::isfinite(sum) || std::abs(sum-dust_e[g])>1e-8*e_scale){
          std::fprintf(stderr,"CHIMES PHOTO BUDGET REJECT reason=phase_group_sum" PHOTO_CONTEXT_FORMAT
              " group=%d phase_sum=%.17g dust_energy=%.17g residual=%.17g Escale=%.17g\n",
              PHOTO_CONTEXT_ARGS,g,sum,dust_e[g],sum-dust_e[g],e_scale);return 7;
        }
        total+=sum;
      }
      if(!std::isfinite(total) || std::abs(total-budget[8])>1e-8*e_scale){
        std::fprintf(stderr,"CHIMES PHOTO BUDGET REJECT reason=phase_total" PHOTO_CONTEXT_FORMAT
            " total=%.17g dust_total=%.17g residual=%.17g Escale=%.17g\n",
            PHOTO_CONTEXT_ARGS,total,budget[8],total-budget[8],e_scale);return 7;
      }
      for(int s=0;s<nphase;++s){
        double energy_sum=0,norm=0;
        for(int g=0;g<ng;++g)energy_sum+=phase_e[s*ng+g];
        for(int axis=0;axis<3;++axis){
          const int m=li+nledger+nphase_energy+s*6+2*axis;
          const double moment=(y[m]-y[m+1])*nh;
          if(!std::isfinite(moment)){
            std::fprintf(stderr,"CHIMES PHOTO BUDGET REJECT reason=phase_moment_nonfinite" PHOTO_CONTEXT_FORMAT
                " phase=%d axis=%d plus=%.17g minus=%.17g\n",
                PHOTO_CONTEXT_ARGS,s,axis,y[m]*nh,y[m+1]*nh);return 7;
          }
          phase_p[s*3+axis]=moment;norm=std::hypot(norm,moment);
        }
        if(!std::isfinite(energy_sum) || norm>energy_sum+1e-8*e_scale){
          std::fprintf(stderr,"CHIMES PHOTO BUDGET REJECT reason=phase_realizability" PHOTO_CONTEXT_FORMAT
              " phase=%d energy=%.17g momentum_norm=%.17g residual=%.17g Escale=%.17g components=(%.17g,%.17g,%.17g)\n",
              PHOTO_CONTEXT_ARGS,s,energy_sum,norm,norm-energy_sum,e_scale,phase_p[s*3],phase_p[s*3+1],phase_p[s*3+2]);return 7;
        }
      }
    }
    std::copy(y,y+ns,next);std::copy(out_n.begin(),out_n.end(),next_number);
    std::copy(out_e.begin(),out_e.end(),next_energy);std::copy(budget.begin(),budget.end(),ledger);
    if(grain_number)std::copy(dust_n.begin(),dust_n.end(),grain_number);
    if(grain_energy)std::copy(dust_e.begin(),dust_e.end(),grain_energy);
    if(phases){
      std::copy(phase_e.begin(),phase_e.end(),phase_energy);
      std::copy(phase_p.begin(),phase_p.end(),phase_moment);
    }
    return 0;
  }catch(...){return 3;}
}

extern "C" int snrt_chimes_band_photo_step(void *handle,int nd,double nh,double dt,double chat,
    const double *old,const double *number,const double *energy,double *next,
    double *next_number,double *next_energy,double *ledger){
  if(!ledger)return 1;
  double budget[10];
  const int status=photo_step(handle,nd,nh,dt,chat,nullptr,nullptr,nullptr,0,old,number,energy,next,next_number,next_energy,budget);
  if(status==0)std::copy(budget,budget+8,ledger);
  return status;
}

extern "C" int snrt_chimes_band_photo_dust_step(void *handle,int nd,double nh,double dt,double chat,
    const double *dust_alpha,const double *old,const double *number,const double *energy,double *next,
    double *next_number,double *next_energy,double *ledger){
  if(!dust_alpha)return 1;
  return photo_step(handle,nd,nh,dt,chat,dust_alpha,nullptr,nullptr,0,old,number,energy,next,next_number,next_energy,ledger);
}

extern "C" int snrt_chimes_band_photo_dust_groups(void *handle,int nd,double nh,double dt,double chat,
    const double *dust_alpha,const double *old,const double *number,const double *energy,double *next,
    double *next_number,double *next_energy,double *ledger,double *grain_number,double *grain_energy){
  if(!dust_alpha || !grain_number || !grain_energy)return 1;
  return photo_step(handle,nd,nh,dt,chat,dust_alpha,nullptr,nullptr,0,old,number,energy,next,next_number,
      next_energy,ledger,grain_number,grain_energy);
}

extern "C" int snrt_chimes_band_photo_molecular_step(void *handle,void *molecules,int nd,
    double nh,double dt,double chat,const double *dust_alpha,const double *shield,double pumping,
    const double *old,const double *number,const double *energy,double *next,
    double *next_number,double *next_energy,double *ledger){
  if(!molecules || !dust_alpha)return 1;
  return photo_step(handle,nd,nh,dt,chat,dust_alpha,
      static_cast<const snrt_chimes_detail::MoleculeBank*>(molecules),shield,pumping,
      old,number,energy,next,next_number,next_energy,ledger);
}

extern "C" int snrt_chimes_band_photo_molecular_groups(void *handle,void *molecules,int nd,
    double nh,double dt,double chat,const double *dust_alpha,const double *shield,double pumping,
    const double *old,const double *number,const double *energy,double *next,
    double *next_number,double *next_energy,double *ledger,double *grain_number,double *grain_energy){
  if(!molecules || !dust_alpha || !grain_number || !grain_energy)return 1;
  return photo_step(handle,nd,nh,dt,chat,dust_alpha,
      static_cast<const snrt_chimes_detail::MoleculeBank*>(molecules),shield,pumping,
      old,number,energy,next,next_number,next_energy,ledger,grain_number,grain_energy);
}

extern "C" int snrt_chimes_band_photo_molecular_phases(void *handle,void *molecules,int nd,
    double nh,double dt,double chat,const double *dust_alpha,const double *shield,double pumping,
    const double *old,const double *number,const double *energy,double *next,
    double *next_number,double *next_energy,double *ledger,double *grain_number,double *grain_energy,
    const double *phase_alpha,const double *directions,double *phase_energy,double *phase_moment){
  if(!molecules || !dust_alpha || !grain_number || !grain_energy || !phase_alpha ||
      !directions || !phase_energy || !phase_moment)return 1;
  return photo_step(handle,nd,nh,dt,chat,dust_alpha,
      static_cast<const snrt_chimes_detail::MoleculeBank*>(molecules),shield,pumping,
      old,number,energy,next,next_number,next_energy,ledger,grain_number,grain_energy,
      phase_alpha,directions,phase_energy,phase_moment);
}

extern "C" int snrt_chimes_band_photo_molecular_emission(void *handle,void *molecules,int nd,
    double nh,double dt,double chat,const double *dust_alpha,const double *shield,double pumping,
    const double *old,const double *number,const double *energy,double *next,
    double *next_number,double *next_energy,double *ledger,double *grain_number,double *grain_energy,
    const double *emitted_number,const double *emitted_energy,const double *weights){
  if(!molecules || !dust_alpha || !grain_number || !grain_energy ||
      !emitted_number || !emitted_energy || !weights)return 1;
  return photo_step(handle,nd,nh,dt,chat,dust_alpha,
      static_cast<const snrt_chimes_detail::MoleculeBank*>(molecules),shield,pumping,
      old,number,energy,next,next_number,next_energy,ledger,grain_number,grain_energy,
      nullptr,nullptr,nullptr,nullptr,emitted_number,emitted_energy,weights);
}
