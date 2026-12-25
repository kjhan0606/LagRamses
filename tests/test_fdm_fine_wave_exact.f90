program test_fdm_fine_wave_exact
  use amr_parameters, only: dp
  use fdm_fine_wave
  implicit none
  include 'mpif.h'

  integer :: info, myid, nproc, failed
  real(dp) :: u_err16, u_err32, u_ratio
  real(dp) :: err16, err32, ratio, g16_err

  call MPI_INIT(info)
  call MPI_COMM_RANK(MPI_COMM_WORLD, myid, info)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, nproc, info)

  failed = 0

  call run_audit_nonconvex(failed)

  ! Uniform-mesh 4th-order interior convergence: (n_fine_lev=0, shape=0, k=(2,1,0))
  call run_patch_plane_wave(16, 0, 0, 2, 1, 0, u_err16, failed, 'UNIFORM_PLANE')
  call run_patch_plane_wave(32, 0, 0, 2, 1, 0, u_err32, failed, 'UNIFORM_PLANE')
  if (u_err32 > 0.0d0) then
     u_ratio = u_err16 / u_err32
  else
     u_ratio = 999.0d0
  end if
  if (myid == 0) then
     write(*,'(A,I0,A,ES12.4,A,ES12.4,A,F8.3)') &
          'UNIFORM_CONVERGENCE nproc=', nproc, ' err16=', u_err16, ' err32=', u_err32, ' ratio=', u_ratio
  end if
  if (u_ratio < 14.0d0) then
     if (myid == 0) write(*,'(A)') 'FAIL: uniform 4th-order convergence ratio < 14.0'
     failed = failed + 1
  end if

  ! Cross-seam convergence on non-convex L-shaped patch (n_fine_lev=1, shape=1, k=(1,1,0))
  call run_patch_plane_wave(16, 1, 1, 1, 1, 0, err16, failed, 'PATCH_PLANE')
  call run_patch_plane_wave(32, 1, 1, 1, 1, 0, err32, failed, 'PATCH_PLANE')
  if (err32 > 0.0d0) then
     ratio = err16 / err32
  else
     ratio = 999.0d0
  end if
  if (myid == 0) then
     write(*,'(A,I0,A,ES12.4,A,ES12.4,A,F8.3)') &
          'EXACT_CONVERGENCE nproc=', nproc, ' err16=', err16, ' err32=', err32, ' ratio=', ratio
  end if
  if (ratio < 3.0d0 .or. err16 >= 5.0d-3) then
     if (myid == 0) write(*,'(A)') 'FAIL: cross-seam convergence gate failed (need ratio >= 3.0, err16 < 5e-3)'
     failed = failed + 1
  end if

  ! Official CosmoLag G16 benchmark: fdm_patch(32, 1, 1, 2, 1, 0) -> psi_rms < 1.5e-3, mass_err < 1e-12
  call run_patch_plane_wave(32, 1, 1, 2, 1, 0, g16_err, failed, 'G16_FINE_PLANE')
  if (g16_err >= 1.5d-3) then
     if (myid == 0) write(*,'(A)') 'FAIL: G16_FINE_PLANE psi_rms >= 1.5e-3'
     failed = failed + 1
  end if

  call run_moving_gaussian_remesh(failed)

  ! Official CosmoLag G16 tests: FINE_GRAVITY, FDM_FLUID, FDM_HOLE, FDM_DRAG
  call run_fine_gravity(failed)
  call run_fdm_fluid_suite(failed)
  call run_fdm_hole_suite(failed)
  call run_fdm_drag_suite(failed)

  call fdm_fine_free()
  if (failed /= 0) then
     if (myid == 0) write(*,'(A,I0)') 'FDM_FINE_WAVE_EXACT_FAIL count=', failed
     call MPI_ABORT(MPI_COMM_WORLD, 1, info)
  else
     if (myid == 0) write(*,'(A,I0)') 'FDM_FINE_WAVE_EXACT_PASS nproc=', nproc
  end if
  call MPI_FINALIZE(info)

contains

  subroutine run_audit_nonconvex(fail_cnt)
    integer, intent(inout) :: fail_cnt
    real(dp), parameter :: PI = 3.1415926535897932384626433832795d0
    real(dp) :: null_d, vol_d, herm_e, h, re_v, im_v, x(3), w, lsum, lsum_g
    integer :: lv_rel, nb, b, i, j, k, ierr
    logical :: is_lf

    ! 3-level non-convex L-shaped mesh (base 16^3 + 2 fine levels, shape=1)
    call fdm_fine_test_build_patch(MPI_COMM_WORLD, 16, 2, 1, 1.0d0)
    call fdm_fine_test_audit(null_d, vol_d, herm_e)

    ! Compute reproducible L(psi) norm checksum for 1-rank vs 4-rank parity
    do lv_rel = 0, 2
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   re_v = cos(2.0d0*PI*(x(1) - 2.0d0*x(2) + x(3))) + 0.25d0*sin(2.0d0*PI*(2.0d0*x(1) + x(3)))
                   call fdm_fine_test_set_cell(re_v, 0.0d0, lv_rel, b, i, j, k)
                end do
             end do
          end do
       end do
    end do
    call fdm_fine_test_apply_l()
    lsum = 0.0d0
    do lv_rel = 0, 2
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   if (is_lf) lsum = lsum + (h**3) * w * (re_v * re_v)
                end do
             end do
          end do
       end do
    end do
    call MPI_ALLREDUCE(lsum, lsum_g, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)

    if (myid == 0) then
       write(*,'(A,I0,A,ES11.3,A,ES11.3,A,ES11.3,A,ES22.14)') &
            'AUDIT_NONCONVEX nproc=', nproc, ' null=', null_d, ' vol=', vol_d, &
            ' herm=', herm_e, ' Lpsi_norm2=', lsum_g
    end if
    if (null_d > 1.0d-12 .or. vol_d > 1.0d-12 .or. herm_e > 1.0d-13) fail_cnt = fail_cnt + 1
  end subroutine run_audit_nonconvex

  subroutine run_patch_plane_wave(n_base, n_fine_lev, shape, kx, ky, kz, psi_rms_err, fail_cnt, label)
    integer, intent(in) :: n_base, n_fine_lev, shape, kx, ky, kz
    real(dp), intent(out) :: psi_rms_err
    integer, intent(inout) :: fail_cnt
    character(len=*), intent(in) :: label
    real(dp), parameter :: PI = 3.1415926535897932384626433832795d0
    real(dp), parameter :: hb = 1.0d-3
    real(dp) :: k2, tau, dtau, m0, m1, m_err, h, re_v, im_v, x(3), w, ph
    real(dp) :: err2, err2_g, vol_sum, vol_g, exact_re, exact_im, turn
    integer :: lv_rel, nb, b, i, j, k, s, nsteps, terms, ierr
    logical :: is_lf

    call fdm_fine_test_build_patch(MPI_COMM_WORLD, n_base, n_fine_lev, shape, 1.0d0)
    do lv_rel = 0, n_fine_lev
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   ph = 2.0d0*PI*(kx*x(1) + ky*x(2) + kz*x(3))
                   call fdm_fine_test_set_cell(cos(ph), sin(ph), lv_rel, b, i, j, k)
                end do
             end do
          end do
       end do
    end do
    m0 = fdm_fine_test_mass()
    k2 = (2.0d0*PI)**2 * dble(kx*kx + ky*ky + kz*kz)
    tau = 2.0d0*PI / (hb * k2) * sqrt(dble(kx*kx + ky*ky + kz*kz))
    nsteps = 20
    dtau = tau / dble(nsteps)
    do s = 1, nsteps
       call fdm_fine_test_drift(hb, dtau, terms)
    end do
    m1 = fdm_fine_test_mass()
    m_err = abs(m1 / m0 - 1.0d0)

    turn = -0.5d0 * hb * k2 * tau
    err2 = 0.0d0; vol_sum = 0.0d0
    do lv_rel = 0, n_fine_lev
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   if (.not. is_lf) cycle
                   ph = 2.0d0*PI*(kx*x(1) + ky*x(2) + kz*x(3)) + turn
                   exact_re = cos(ph); exact_im = sin(ph)
                   err2 = err2 + (h**3) * w * ((re_v - exact_re)**2 + (im_v - exact_im)**2)
                   vol_sum = vol_sum + (h**3) * w
                end do
             end do
          end do
       end do
    end do
    call MPI_ALLREDUCE(err2, err2_g, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(vol_sum, vol_g, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    psi_rms_err = sqrt(err2_g / vol_g)
    if (myid == 0) then
       write(*,'(A,A,I0,A,I0,A,ES11.3,A,ES11.3,A,I0)') &
            trim(label), ' n_base=', n_base, ' nproc=', nproc, &
            ' mass_err=', m_err, ' psi_rms=', psi_rms_err, ' cheb_terms=', terms
    end if
    if (m_err > 1.0d-12) fail_cnt = fail_cnt + 1
  end subroutine run_patch_plane_wave

  subroutine run_moving_gaussian_remesh(fail_cnt)
    integer, intent(inout) :: fail_cnt
    real(dp), parameter :: PI = 3.1415926535897932384626433832795d0
    real(dp), parameter :: TWOPI = 2.0d0 * PI
    real(dp), parameter :: s0 = 0.05d0, hb = 1.0955156d-3
    real(dp) :: tau, dtau, v_x, m0, m1, m_err, rem_err, max_rem_err
    real(dp) :: h, re_v, im_v, x(3), w, dx0, dy0, dz0, r2, amp, ph, r_dens, wv
    real(dp) :: c_re(3), c_im(3), g_re(3), g_im(3), ms, ms_g, s2_ratio(3), pos_err, shift_x
    integer :: lv_rel, nb, b, i, j, k, s, nsteps, terms, ierr
    logical :: is_lf

    tau = 2.0d0 * s0 * s0 / hb
    v_x = TWOPI * 4.0d0 * hb
    nsteps = 16
    dtau = tau / dble(nsteps)
    shift_x = 0.40d0

    ! 32^3 base + 64^3 moving fine patch (16 fine cells/lambda_dB, side=8 blocks)
    call fdm_fine_test_build_patch(MPI_COMM_WORLD, 32, 1, 0, 1.0d0)
    call fdm_fine_test_remesh_like(MPI_COMM_WORLD, 32, 1, shift_x, 1.0d0, rem_err)

    do lv_rel = 0, 1
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   dx0 = x(1) - 0.40d0; dx0 = dx0 - dnint(dx0)
                   dy0 = x(2) - 0.50d0; dy0 = dy0 - dnint(dy0)
                   dz0 = x(3) - 0.50d0; dz0 = dz0 - dnint(dz0)
                   r2 = dx0*dx0 + dy0*dy0 + dz0*dz0
                   amp = exp(-r2 / (4.0d0 * s0 * s0))
                   ph = (v_x / hb) * x(1)
                   call fdm_fine_test_set_cell(amp*cos(ph), amp*sin(ph), lv_rel, b, i, j, k)
                end do
             end do
          end do
       end do
    end do
    m0 = fdm_fine_test_mass()
    max_rem_err = 0.0d0
    do s = 1, nsteps
       call fdm_fine_test_drift(hb, dtau, terms)
       shift_x = modulo(0.40d0 + v_x * dtau * dble(s), 1.0d0)
       call fdm_fine_test_remesh_like(MPI_COMM_WORLD, 32, 1, shift_x, 1.0d0, rem_err)
       max_rem_err = max(max_rem_err, rem_err)
    end do
    m1 = fdm_fine_test_mass()
    m_err = abs(m1 / m0 - 1.0d0)

    c_re = 0.0d0; c_im = 0.0d0; ms = 0.0d0
    do lv_rel = 0, 1
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   if (.not. is_lf) cycle
                   r_dens = re_v*re_v + im_v*im_v
                   wv = (h**3) * w * r_dens
                   ms = ms + wv
                   c_re = c_re + wv * cos(TWOPI * x)
                   c_im = c_im + wv * sin(TWOPI * x)
                end do
             end do
          end do
       end do
    end do
    call MPI_ALLREDUCE(ms, ms_g, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(c_re, g_re, 3, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(c_im, g_im, 3, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    do i = 1, 3
       s2_ratio(i) = (-log(hypot(g_re(i), g_im(i)) / ms_g) / (0.5d0 * TWOPI * TWOPI)) / (2.0d0 * s0 * s0)
    end do
    pos_err = atan2(g_im(1), g_re(1)) / TWOPI - (0.40d0 + v_x * tau)
    pos_err = abs(pos_err - dnint(pos_err))
    if (myid == 0) then
       write(*,'(A,I0,A,ES11.3,A,ES11.3,A,ES11.3,A,3F10.6)') &
            'MOVING_GAUSSIAN nproc=', nproc, ' mass_err=', m_err, &
            ' max_remesh=', max_rem_err, ' pos_err=', pos_err, ' s2_ratio=', s2_ratio
    end if
    if (m_err > 1.0d-12) fail_cnt = fail_cnt + 1
    if (max_rem_err > 1.0d-3) fail_cnt = fail_cnt + 1
    if (pos_err > 1.5d-3) fail_cnt = fail_cnt + 1
    if (any(abs(s2_ratio - 1.0d0) > 1.5d-2)) fail_cnt = fail_cnt + 1
  end subroutine run_moving_gaussian_remesh

  pure function hash01(id_in, salt) result(u)
    integer(8), intent(in) :: id_in
    integer, intent(in) :: salt
    real(dp) :: u
    integer(8) :: z
    z = id_in * 6364136223846793005_8 + int(salt, 8) * 1442695040888963407_8
    z = ieor(z, ishft(z, -30)) * (-4658895280553007687_8)
    z = ieor(z, ishft(z, -27)) * (-7723592293110705685_8)
    z = ieor(z, ishft(z, -31))
    u = dble(iand(ishft(z, -11), 9007199254740991_8)) / 9007199254740992.0d0
  end function hash01

  subroutine run_fine_gravity(fail_cnt)
    integer, intent(inout) :: fail_cnt
    real(dp), parameter :: PI = 3.1415926535897932384626433832795d0
    real(dp), parameter :: TWOPI = 2.0d0 * PI
    integer, parameter :: n_base = 32, n_fine_lev = 2, shape_id = 0, kk = 2
    integer, parameter :: n_hash = 24, n_dense = 2 * n_base
    real(dp), parameter :: eps = 0.01d0, a_sc = 0.5d0, om = 0.3d0
    real(dp) :: fourpi, kx, unit_p, h, re_v, im_v, x(3), w, phi_v, err_v
    real(dp) :: w_s, w_s_g, w_top, w_top_g, p_s, p_s_g, p_top, p_top_g
    real(dp) :: pull_num, pull_num_g, pull_den, pull_den_g, pull_e2, pull_e2_g, pull_top, pull_top_g
    real(dp) :: pull_val, t_val, e_val, qx, qy, qz
    real(dp), allocatable :: xpts(:,:), mpts(:), gpts(:,:)
    integer :: lv_rel, nb, b, i, j, k, npts, idx, rc, ierr
    integer(8) :: pid
    logical :: is_lf

    fourpi = 1.5d0 * om * a_sc
    kx = TWOPI * dble(kk)
    unit_p = fourpi * eps / (kx * kx)

    ! Part 1: perturbed wave + 24^3 deterministic-hash tracer particles
    npts = n_hash * n_hash * n_hash
    allocate(xpts(3, npts), mpts(npts), gpts(3, npts))
    idx = 0
    do k = 0, n_hash - 1
       do j = 0, n_hash - 1
          do i = 0, n_hash - 1
             idx = idx + 1
             pid = int(idx, 8)
             xpts(1, idx) = hash01(pid, 1)
             xpts(2, idx) = hash01(pid, 2)
             xpts(3, idx) = hash01(pid, 3)
             mpts(idx) = 1.0d-9 / dble(npts)
          end do
       end do
    end do

    call fdm_fine_test_build_patch(MPI_COMM_WORLD, n_base, n_fine_lev, shape_id, 1.0d0)
    do lv_rel = 0, n_fine_lev
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   call fdm_fine_test_set_cell(sqrt(1.0d0 + eps * cos(kx * x(1))), 0.0d0, lv_rel, b, i, j, k)
                end do
             end do
          end do
       end do
    end do
    call fdm_fine_test_point_gravity(fourpi, npts, xpts, mpts, gpts, rc, .false.)
    if (rc /= 0) then
       if (myid == 0) write(*,'(A,I0)') 'FAIL: FINE_GRAVITY wave rc=', rc
       fail_cnt = fail_cnt + 1
    end if

    w_s = 0.0d0; w_top = 0.0d0
    do lv_rel = 0, n_fine_lev
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   if (.not. is_lf) cycle
                   call fdm_fine_test_get_phi(lv_rel, b, i, j, k, phi_v)
                   err_v = phi_v / unit_p + cos(kx * x(1))
                   w_s = w_s + (h**3) * err_v * err_v
                   w_top = max(w_top, abs(err_v))
                end do
             end do
          end do
       end do
    end do
    call MPI_ALLREDUCE(w_s, w_s_g, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(w_top, w_top_g, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
    w_s_g = sqrt(w_s_g)

    pull_num = 0.0d0; pull_den = 0.0d0; pull_e2 = 0.0d0; pull_top = 0.0d0
    do idx = 1, npts
       t_val = sin(kx * xpts(1, idx))
       e_val = gpts(1, idx) / (unit_p * kx) + t_val
       pull_num = pull_num - (gpts(1, idx) / (unit_p * kx)) * t_val
       pull_den = pull_den + t_val * t_val
       pull_e2 = pull_e2 + (e_val * e_val + (gpts(2, idx)**2 + gpts(3, idx)**2) / (unit_p * kx)**2) / dble(npts)
       pull_top = max(pull_top, abs(e_val))
    end do
    pull_num_g = pull_num; pull_den_g = pull_den
    pull_e2_g = sqrt(pull_e2); pull_top_g = pull_top
    pull_val = pull_num_g / pull_den_g
    deallocate(xpts, mpts, gpts)

    ! Part 2: dense 64^3 Zel'dovich particle lattice + uniform wave
    npts = n_dense * n_dense * n_dense
    allocate(xpts(3, npts), mpts(npts), gpts(3, npts))
    idx = 0
    do k = 0, n_dense - 1
       qz = (dble(k) + 0.5d0) / dble(n_dense)
       do j = 0, n_dense - 1
          qy = (dble(j) + 0.5d0) / dble(n_dense)
          do i = 0, n_dense - 1
             qx = (dble(i) + 0.5d0) / dble(n_dense)
             idx = idx + 1
             xpts(1, idx) = modulo(qx - (eps / kx) * sin(kx * qx), 1.0d0)
             xpts(2, idx) = qy
             xpts(3, idx) = qz
             mpts(idx) = 1.0d0 / dble(npts)
          end do
       end do
    end do
    call fdm_fine_test_build_patch(MPI_COMM_WORLD, n_base, n_fine_lev, shape_id, 1.0d0)
    do lv_rel = 0, n_fine_lev
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_set_cell(1.0d0, 0.0d0, lv_rel, b, i, j, k)
                end do
             end do
          end do
       end do
    end do
    call fdm_fine_test_point_gravity(fourpi, npts, xpts, mpts, gpts, rc, .false.)
    if (rc /= 0) then
       if (myid == 0) write(*,'(A,I0)') 'FAIL: FINE_GRAVITY particles rc=', rc
       fail_cnt = fail_cnt + 1
    end if
    p_s = 0.0d0; p_top = 0.0d0
    do lv_rel = 0, n_fine_lev
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   if (.not. is_lf) cycle
                   call fdm_fine_test_get_phi(lv_rel, b, i, j, k, phi_v)
                   err_v = phi_v / unit_p + cos(kx * x(1)) + 0.25d0 * eps * cos(2.0d0 * kx * x(1))
                   p_s = p_s + (h**3) * err_v * err_v
                   p_top = max(p_top, abs(err_v))
                end do
             end do
          end do
       end do
    end do
    call MPI_ALLREDUCE(p_s, p_s_g, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(p_top, p_top_g, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
    p_s_g = sqrt(p_s_g)
    deallocate(xpts, mpts, gpts)

    if (myid == 0) then
       write(*,'(A,I0,A,ES11.3,A,ES11.3,A,ES11.3,A,F10.6)') &
            'FINE_GRAVITY nproc=', nproc, ' wave_err=', w_s_g, ' particles_err=', p_s_g, &
            ' pull_err=', pull_e2_g, ' pull=', pull_val
    end if
    if (max(w_s_g, p_s_g, pull_e2_g) >= 3.0d-4) then
       if (myid == 0) write(*,'(A)') 'FAIL: FINE_GRAVITY gate >= 3.0e-4'
       fail_cnt = fail_cnt + 1
    end if
  end subroutine run_fine_gravity

  subroutine free_wave_axis_modes(eps_v, flow_v, hb, c_modes)
    real(dp), intent(in) :: eps_v, flow_v, hb
    complex(dp), intent(out) :: c_modes(0:255)
    real(dp), parameter :: TWOPI = 6.283185307179586476925286766559d0
    integer, parameter :: FREE_M = 256
    integer :: m, j
    real(dp) :: x_j, amp_j, ph_j
    do m = 0, FREE_M - 1
       c_modes(m) = (0.0d0, 0.0d0)
       do j = 0, FREE_M - 1
          x_j = dble(j) / dble(FREE_M)
          amp_j = sqrt(1.0d0 + eps_v * cos(TWOPI * x_j))
          ph_j = flow_v * sin(TWOPI * x_j) / (TWOPI * hb) - TWOPI * dble(modulo(j * m, FREE_M)) / dble(FREE_M)
          c_modes(m) = c_modes(m) + cmplx(amp_j * cos(ph_j), amp_j * sin(ph_j), dp) / dble(FREE_M)
       end do
    end do
  end subroutine free_wave_axis_modes

  subroutine eval_free_axis(n_max, turns_a, hb, tau, c_modes, tab)
    integer, intent(in) :: n_max, turns_a
    real(dp), intent(in) :: hb, tau
    complex(dp), intent(in) :: c_modes(0:255)
    complex(dp), intent(out) :: tab(0:2*n_max)
    real(dp), parameter :: TWOPI = 6.283185307179586476925286766559d0
    integer, parameter :: FREE_M = 256
    integer :: i, m
    real(dp) :: km, ph
    complex(dp) :: z
    do i = 0, 2 * n_max
       z = (0.0d0, 0.0d0)
       do m = -FREE_M / 2, FREE_M / 2 - 1
          km = TWOPI * dble(m + turns_a)
          ph = km * dble(i) / dble(2 * n_max) - 0.5d0 * hb * km * km * tau
          z = z + c_modes(modulo(m, FREE_M)) * cmplx(cos(ph), sin(ph), dp)
       end do
       tab(i) = z
    end do
  end subroutine eval_free_axis

  subroutine run_one_fdm_fluid(n_base, n_fine_lev, n_fluid_lev, shape_id, rho_err, ph_err, mass_err, fail_cnt)
    integer, intent(in) :: n_base, n_fine_lev, n_fluid_lev, shape_id
    real(dp), intent(out) :: rho_err(2), ph_err(2), mass_err
    integer, intent(inout) :: fail_cnt
    real(dp), parameter :: TWOPI = 6.283185307179586476925286766559d0
    real(dp), parameter :: hb = 1.0d-3, tau = 2.0d0
    integer, parameter :: nsteps = 20
    real(dp) :: eps_a(3), flow_a(3), h, re_v, im_v, x(3), w, v_c
    real(dp) :: m0, m1, err_r(2), err_p(2), err_rg(2), err_pg(2), vol_s(2), vol_g(2)
    real(dp) :: rho_f, s_f, d_e, p_e
    integer :: turns_a(3), n_max, lv_rel, nb, b, i, j, k, a, s, terms, w_idx, ierr, ix(3)
    complex(dp) :: c_mod(0:255, 3), z_v, want_v, prod_v
    complex(dp), allocatable :: tab(:,:)
    logical :: is_lf

    eps_a = [0.4d0, 0.2d0, 0.4d0 / 3.0d0]
    flow_a = [0.02d0, 0.01d0, 0.02d0 / 3.0d0]
    turns_a = [2, -1, 0]
    n_max = n_base * (2**n_fine_lev)
    allocate(tab(0:2*n_max, 3))
    do a = 1, 3
       call free_wave_axis_modes(eps_a(a), flow_a(a), hb, c_mod(:, a))
       call eval_free_axis(n_max, turns_a(a), hb, 0.0d0, c_mod(:, a), tab(:, a))
    end do

    call fdm_fine_test_build_fluid_patch(MPI_COMM_WORLD, n_base, n_fine_lev, n_fluid_lev, shape_id, 1.0d0)
    call fdm_fine_test_set_turns(turns_a)
    call fdm_fine_test_set_mean(1.0d0)

    do lv_rel = 0, n_fine_lev
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   if (lv_rel < n_fluid_lev) then
                      rho_f = 1.0d0; s_f = 0.0d0
                      do a = 1, 3
                         rho_f = rho_f * (1.0d0 + eps_a(a) * cos(TWOPI * x(a)))
                         s_f = s_f + flow_a(a) * sin(TWOPI * x(a)) / TWOPI
                      end do
                      call fdm_fine_test_set_cell(rho_f, s_f, lv_rel, b, i, j, k)
                   else
                      do a = 1, 3
                         ix(a) = floor(x(a) * dble(2 * n_max) + 0.5d0)
                      end do
                      want_v = tab(ix(1), 1) * tab(ix(2), 2) * tab(ix(3), 3)
                      call fdm_fine_test_set_cell(real(want_v, dp), aimag(want_v), lv_rel, b, i, j, k)
                   end if
                end do
             end do
          end do
       end do
    end do

    m0 = fdm_fine_test_mass()
    do s = 1, nsteps
       call fdm_fine_test_drift(hb, tau / dble(nsteps), terms)
    end do
    m1 = fdm_fine_test_mass()
    mass_err = abs(m1 / m0 - 1.0d0)

    do a = 1, 3
       call eval_free_axis(n_max, turns_a(a), hb, tau, c_mod(:, a), tab(:, a))
    end do

    err_r = 0.0d0; err_p = 0.0d0; vol_s = 0.0d0
    do lv_rel = 0, n_fine_lev
       call fdm_fine_test_get_info(lv_rel, nb, h)
       w_idx = merge(2, 1, lv_rel >= n_fluid_lev)
       v_c = h**3
       do b = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, b, i, j, k, re_v, im_v, is_lf, x, w)
                   if (.not. is_lf) cycle
                   do a = 1, 3
                      ix(a) = floor(x(a) * dble(2 * n_max) + 0.5d0)
                   end do
                   want_v = tab(ix(1), 1) * tab(ix(2), 2) * tab(ix(3), 3)
                   if (lv_rel < n_fluid_lev) then
                      s_f = im_v / hb + TWOPI * (dble(turns_a(1))*x(1) + dble(turns_a(2))*x(2) + dble(turns_a(3))*x(3))
                      z_v = sqrt(max(re_v, 0.0d0)) * cmplx(cos(s_f), sin(s_f), dp)
                   else
                      z_v = cmplx(re_v, im_v, dp)
                   end if
                   d_e = (real(z_v, dp)**2 + aimag(z_v)**2) / (real(want_v, dp)**2 + aimag(want_v)**2) - 1.0d0
                   prod_v = z_v * conjg(want_v)
                   p_e = atan2(aimag(prod_v), real(prod_v, dp))
                   err_r(w_idx) = err_r(w_idx) + v_c * d_e * d_e
                   err_p(w_idx) = err_p(w_idx) + v_c * p_e * p_e
                   vol_s(w_idx) = vol_s(w_idx) + v_c
                end do
             end do
          end do
       end do
    end do
    call MPI_ALLREDUCE(err_r, err_rg, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(err_p, err_pg, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(vol_s, vol_g, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    do w_idx = 1, 2
       rho_err(w_idx) = sqrt(err_rg(w_idx) / max(vol_g(w_idx), 1.0d-300))
       ph_err(w_idx) = sqrt(err_pg(w_idx) / max(vol_g(w_idx), 1.0d-300))
    end do
    deallocate(tab)
    if (myid == 0) then
       write(*,'(A,I0,A,I0,A,I0,A,I0,A,ES11.3,A,2ES11.3,A,2ES11.3)') &
            'FDM_FLUID n=', n_base, ' lev=', n_fine_lev, ' fl=', n_fluid_lev, ' nproc=', nproc, &
            ' mass_err=', mass_err, ' rho_err=', rho_err, ' ph_err=', ph_err
    end if
    if (mass_err >= 1.0d-13) fail_cnt = fail_cnt + 1
  end subroutine run_one_fdm_fluid

  subroutine run_fdm_fluid_suite(fail_cnt)
    integer, intent(inout) :: fail_cnt
    real(dp) :: r32(2), p32(2), m32, r64(2), p64(2), m64, r2(2), p2(2), m2
    integer :: w_idx
    call run_one_fdm_fluid(32, 1, 1, 1, r32, p32, m32, fail_cnt)
    call run_one_fdm_fluid(64, 1, 1, 1, r64, p64, m64, fail_cnt)
    call run_one_fdm_fluid(32, 2, 2, 1, r2,  p2,  m2,  fail_cnt)
    do w_idx = 1, 2
       if (.not. (4.0d0 * r64(w_idx) < r32(w_idx) .and. r32(w_idx) < 7.0d-3)) then
          if (myid == 0) write(*,'(A,I0)') 'FAIL: FDM_FLUID rho convergence side=', w_idx
          fail_cnt = fail_cnt + 1
       end if
       if (.not. (4.0d0 * p64(w_idx) < p32(w_idx) .and. p32(w_idx) < 7.0d-3)) then
          if (myid == 0) write(*,'(A,I0)') 'FAIL: FDM_FLUID phase convergence side=', w_idx
          fail_cnt = fail_cnt + 1
       end if
    end do
    if (max(r2(1), r2(2)) >= 5.0d-3) then
       if (myid == 0) write(*,'(A)') 'FAIL: FDM_FLUID 2-level rho_err >= 5e-3'
       fail_cnt = fail_cnt + 1
    end if
  end subroutine run_fdm_fluid_suite

  subroutine run_one_fdm_hole(levels, turns, hole_cells, bohr_cells, e_ratio, least_ov, fail_cnt)
    integer, intent(in) :: levels
    real(dp), intent(in) :: turns, hole_cells
    real(dp), intent(out) :: bohr_cells, e_ratio, least_ov
    integer, intent(inout) :: fail_cnt
    real(dp), parameter :: PI = 3.1415926535897932384626433832795d0
    real(dp), parameter :: TWOPI = 2.0d0 * PI
    real(dp), parameter :: hb = 1.0d-3, om = 0.3d0, a1 = 0.5d0, b = 1.0d0 / 64.0d0, courant = 0.5d0
    integer, parameter :: n_base = 32
    real(dp) :: fourpi, m_bh, x_bh(3,1), m_arr(1), g_arr(3,1), e_exact, dt0, big_t, dt
    real(dp) :: h, re_v, im_v, x(3), w, dx_v(3), r_v, want_v, phase, last_p, now_p, dph
    real(dp) :: c_loc(3), c_glb(3)
    integer :: top_rel, lv_rel, nb, bi, i, j, k, a, s, steps, rc, terms, ierr
    logical :: is_lf

    fourpi = 1.5d0 * om * a1
    m_bh = 4.0d0 * PI * hb * hb / (fourpi * b)
    x_bh(:, 1) = [0.5d0, 0.5d0, 0.5d0]
    m_arr(1) = m_bh
    e_exact = -0.5d0 * hb * hb / (b * b) * (1.0d0 - 2.0d0 * 2.837297d0 * b + 4.0d0 * PI * b * b * b)

    if (hole_cells > 0.0d0) then
       call fdm_fine_test_build_hole_mesh(MPI_COMM_WORLD, n_base, levels, hole_cells, hb, fourpi, m_bh, x_bh(:,1), 1.0d0, top_rel)
    else
       call fdm_fine_test_build_patch(MPI_COMM_WORLD, n_base, levels, 0, 1.0d0)
       top_rel = levels
    end if
    bohr_cells = b * dble(n_base * (2**top_rel))

    do lv_rel = 0, top_rel
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do bi = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_get_cell(lv_rel, bi, i, j, k, re_v, im_v, is_lf, x, w)
                   dx_v = x - x_bh(:, 1)
                   dx_v = dx_v - dnint(dx_v)
                   r_v = sqrt(dx_v(1)**2 + dx_v(2)**2 + dx_v(3)**2)
                   call fdm_fine_test_set_cell(1.0d-6 * exp(-r_v / b), 0.0d0, lv_rel, bi, i, j, k)
                end do
             end do
          end do
       end do
    end do

    call fdm_fine_test_point_gravity(fourpi, 1, x_bh, m_arr, g_arr, rc)
    if (rc /= 0) then
       if (myid == 0) write(*,'(A,I0)') 'FAIL: FDM_HOLE init gravity rc=', rc
       fail_cnt = fail_cnt + 1
    end if
    call fdm_fine_test_dt_courant(hb, fourpi, dt0)
    dt0 = courant * dt0
    big_t = turns * TWOPI * hb / abs(e_exact)
    steps = ceiling(big_t / dt0)
    dt = big_t / dble(steps)

    phase = 0.0d0; last_p = 0.0d0; least_ov = 1.0d0
    do s = 0, steps
       if (s > 0) then
          call fdm_fine_test_kick(hb, 0.5d0 * dt)
          call fdm_fine_test_drift(hb, dt, terms)
          call fdm_fine_test_point_gravity(fourpi, 1, x_bh, m_arr, g_arr, rc)
          call fdm_fine_test_kick(hb, 0.5d0 * dt)
       end if
       c_loc = 0.0d0
       do lv_rel = 0, top_rel
          call fdm_fine_test_get_info(lv_rel, nb, h)
          do bi = 1, nb
             do k = 0, 7
                do j = 0, 7
                   do i = 0, 7
                      call fdm_fine_test_get_cell(lv_rel, bi, i, j, k, re_v, im_v, is_lf, x, w)
                      if (.not. is_lf) cycle
                      dx_v = x - x_bh(:, 1)
                      dx_v = dx_v - dnint(dx_v)
                      r_v = sqrt(dx_v(1)**2 + dx_v(2)**2 + dx_v(3)**2)
                      want_v = 1.0d-6 * exp(-r_v / b)
                      c_loc(1) = c_loc(1) + (h**3) * want_v * re_v
                      c_loc(2) = c_loc(2) + (h**3) * want_v * im_v
                      c_loc(3) = c_loc(3) + (h**3) * want_v * want_v
                   end do
                end do
             end do
          end do
       end do
       call MPI_ALLREDUCE(c_loc, c_glb, 3, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
       now_p = atan2(c_glb(2), c_glb(1))
       dph = now_p - last_p
       dph = dph - TWOPI * dnint(dph / TWOPI)
       phase = phase + dph
       last_p = now_p
       least_ov = min(least_ov, (c_glb(1)**2 + c_glb(2)**2) / (c_glb(3)**2))
    end do
    e_ratio = -phase * hb / big_t / e_exact
    if (myid == 0) then
       write(*,'(A,I0,A,F5.1,A,I0,A,I0,A,F10.6,A,F10.6)') &
            'FDM_HOLE levels=', top_rel, ' bohr_cells=', bohr_cells, ' steps=', steps, &
            ' nproc=', nproc, ' energy_over_exact=', e_ratio, ' least_overlap=', least_ov
    end if
  end subroutine run_one_fdm_hole

  subroutine run_fdm_hole_suite(fail_cnt)
    integer, intent(inout) :: fail_cnt
    real(dp) :: bc2, e2, ov2, bc4, e4, ov4
    call run_one_fdm_hole(2, 0.5d0,  0.0d0, bc2, e2, ov2, fail_cnt)
    call run_one_fdm_hole(3, 0.25d0, 4.0d0, bc4, e4, ov4, fail_cnt)
    if (abs(bc2 - 2.0d0) > 1.0d-9 .or. abs(e2 - 1.0d0) >= 0.04d0) then
       if (myid == 0) write(*,'(A)') 'FAIL: FDM_HOLE bohr_cells=2 gate failed'
       fail_cnt = fail_cnt + 1
    end if
    if (abs(bc4 - 4.0d0) > 1.0d-9 .or. abs(e4 - 1.0d0) >= 0.007d0 .or. ov4 <= 0.9995d0) then
       if (myid == 0) write(*,'(A)') 'FAIL: FDM_HOLE bohr_cells=4 gate failed'
       fail_cnt = fail_cnt + 1
    end if
  end subroutine run_fdm_hole_suite

  function linear_pull_sum(hb, fourpi, m_bh, v_bh, t_val, m_lim) result(f_out)
    real(dp), intent(in) :: hb, fourpi, m_bh, v_bh, t_val
    integer, intent(in) :: m_lim
    real(dp) :: f_out
    real(dp), parameter :: TWOPI = 6.283185307179586476925286766559d0
    integer :: i, j, k
    real(dp) :: k2, nu
    complex(dp) :: w_c, d_c, e_nu
    f_out = 0.0d0
    !$omp parallel do reduction(+:f_out) private(j,i,k2,nu,w_c,d_c,e_nu) schedule(static)
    do k = -m_lim, m_lim
       do j = -m_lim, m_lim
          do i = 1, m_lim
             k2 = TWOPI * TWOPI * dble(i*i + j*j + k*k)
             nu = TWOPI * dble(i) * v_bh * (1.0d0 + 1.0d-7)
             w_c = sqrt(cmplx(0.25d0 * hb * hb * k2 * k2 - fourpi, 0.0d0, dp))
             e_nu = cmplx(cos(nu * t_val), sin(nu * t_val), dp)
             d_c = fourpi * m_bh / (w_c * w_c - nu * nu) * &
                  (1.0d0 - e_nu * (cos(w_c * t_val) - cmplx(0.0d0, nu, dp) / w_c * sin(w_c * t_val)))
             f_out = f_out - 2.0d0 * fourpi * TWOPI * dble(i) / k2 * aimag(d_c)
          end do
       end do
    end do
    !$omp end parallel do
  end function linear_pull_sum

  subroutine run_one_fdm_drag(levels, way, steps, pt_ratio, w_ratio, fail_cnt)
    integer, intent(in) :: levels, steps
    real(dp), intent(in) :: way
    real(dp), intent(out) :: pt_ratio, w_ratio
    integer, intent(inout) :: fail_cnt
    real(dp), parameter :: PI = 3.1415926535897932384626433832795d0
    real(dp), parameter :: TWOPI = 2.0d0 * PI
    integer, parameter :: n_base = 32, kk = 2
    real(dp), parameter :: hb = 1.0d-3, om = 0.3d0, a1 = 1.0d-4, beta = 0.001d0
    real(dp) :: fourpi, v_bh, m_bh, big_t, dt, x_pos, x_bh(3,1), m_arr(1), g_arr(3,1)
    real(dp) :: p_was(3), p_now(3), lin_int, got_int, f0, f1, end_l, h
    integer :: lv_rel, nb, bi, i, j, k, s, rc, terms

    fourpi = 1.5d0 * om * a1
    v_bh = TWOPI * hb * dble(kk)
    m_bh = 4.0d0 * PI * beta * hb * v_bh / fourpi
    big_t = way / v_bh
    dt = big_t / dble(steps)
    x_pos = 0.5d0 - 0.5d0 * way
    x_bh(:, 1) = [x_pos, 0.5d0, 0.5d0]
    m_arr(1) = m_bh

    call fdm_fine_test_build_patch(MPI_COMM_WORLD, n_base, levels, 0, 1.0d0)
    do lv_rel = 0, levels
       call fdm_fine_test_get_info(lv_rel, nb, h)
       do bi = 1, nb
          do k = 0, 7
             do j = 0, 7
                do i = 0, 7
                   call fdm_fine_test_set_cell(1.0d0, 0.0d0, lv_rel, bi, i, j, k)
                end do
             end do
          end do
       end do
    end do
    call fdm_fine_test_point_gravity(fourpi, 1, x_bh, m_arr, g_arr, rc)
    if (rc /= 0) then
       if (myid == 0) write(*,'(A,I0)') 'FAIL: FDM_DRAG init gravity rc=', rc
       fail_cnt = fail_cnt + 1
    end if
    call fdm_fine_test_momentum(hb, p_was)

    lin_int = 0.0d0; got_int = 0.0d0
    do s = 1, steps
       f0 = g_arr(1, 1)
       call fdm_fine_test_kick(hb, 0.5d0 * dt)
       call fdm_fine_test_drift(hb, dt, terms)
       x_pos = x_pos + v_bh * dt
       x_bh(1, 1) = modulo(x_pos, 1.0d0)
       call fdm_fine_test_point_gravity(fourpi, 1, x_bh, m_arr, g_arr, rc)
       call fdm_fine_test_kick(hb, 0.5d0 * dt)
       f1 = g_arr(1, 1)
       got_int = got_int + 0.5d0 * dt * (f0 + f1)
       end_l = linear_pull_sum(hb, fourpi, m_bh, v_bh, dble(s) * dt, 40)
       if (s < steps) then
          lin_int = lin_int + dt * end_l
       else
          lin_int = lin_int + 0.5d0 * dt * end_l
       end if
    end do
    call fdm_fine_test_momentum(hb, p_now)
    pt_ratio = got_int / lin_int
    w_ratio = -(p_now(1) - p_was(1)) / (m_bh * lin_int)
    if (myid == 0) then
       write(*,'(A,I0,A,I0,A,F10.6,A,F10.6,A,ES11.3)') &
            'FDM_DRAG levels=', levels, ' nproc=', nproc, ' point_over_linear=', pt_ratio, &
            ' wave_over_linear=', w_ratio, ' sideways=', abs(p_now(2) - p_was(2)) / abs(m_bh * lin_int)
    end if
  end subroutine run_one_fdm_drag

  subroutine run_fdm_drag_suite(fail_cnt)
    integer, intent(inout) :: fail_cnt
    real(dp) :: pt0, w0, pt1, w1
    call run_one_fdm_drag(0, 0.5d0, 50, pt0, w0, fail_cnt)
    call run_one_fdm_drag(1, 0.1d0, 40, pt1, w1, fail_cnt)
    if (abs(pt0 - 1.0d0) >= 4.0d-3 .or. abs(w0 - 1.0d0) >= 4.0d-3) then
       if (myid == 0) write(*,'(A)') 'FAIL: FDM_DRAG uniform gate >= 4e-3'
       fail_cnt = fail_cnt + 1
    end if
    if (abs(pt1 - 1.0d0) >= 4.0d-3) then
       if (myid == 0) write(*,'(A)') 'FAIL: FDM_DRAG refined gate >= 4e-3'
       fail_cnt = fail_cnt + 1
    end if
  end subroutine run_fdm_drag_suite

end program test_fdm_fine_wave_exact
