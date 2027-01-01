from verify_music_modes import *
mp.mp.dps=40
noise=np.random.default_rng(56).normal(size=(8,8,8))
m=decompose(noise,6,1)
planes=np.column_stack([np.arange(8),*(noise.sum(axis=tuple(i for i in range(3) if i!=j)) for j in range(3))])
a=axis_check(noise,m,planes,1)
assert max(a['relative_residual']) < 1.e-14
bad=axis_check(noise,m,planes[:,[0,3,2,1]],1)
assert min(bad['relative_residual']) > .01
print(json.dumps(dict(axes=a,swapped=bad,common=check_grid(m,6,False,(1024,))[0],relative=check_grid(m,6,True,(2048,4096))[0]),indent=2,allow_nan=False))
