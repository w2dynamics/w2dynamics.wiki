In this tutorial we discuss how to use different interactions in *w2dynamics*. We will solve the tight-binding model of [cite philipp] for density-density and Kanamori interaction, and also calculate spectral functions.

---

### The model

As input we need the Hamiltonian in the *wannier90* format, i.e. on discrete points in the Brillouin zone.

```python
### make_hk.py
import numpy as np

### number of k-points in each dimension
kpoints = 40

### generate k-grid
kmesh = np.linspace(-1, 1, kpoints, endpoint=False)
Hk = np.zeros(shape=(2,2,kpoints**2))

### implement formula (1) in PhysRevB.82.235123
A=np.zeros(shape=(2,2))
B=np.zeros(shape=(2,2))
C=np.zeros(shape=(2,2))
D=np.zeros(shape=(2,2))

A[0,0]=0.45
A[1,1]=0.17

B[0,1]=0.28
B[1,0]=0.28

C[0,0]=0.09
C[1,1]=0.03

D[1,1]=0.15

cosk = np.cos(kmesh*np.pi)

Hk = -2*(cosk[:,None,None,None] + cosk[None,:,None,None]) * A[None,None,:,:] \
      +2*(cosk[:,None,None,None] - cosk[None,:,None,None]) * B[None,None,:,:] \
      -4*(cosk[:,None,None,None] * cosk[None,:,None,None]) * C[None,None,:,:] \
      + D[None,None,:,:]

### in the paper, there is a global minus sign missing
Hk=-Hk

# write hamiltonian in the wannier90 format to file
myfile=open('2d_philipp.hk','w')

# header: no. of k-points, no. of wannier functions(bands), no. of bands (ignored)
myfile.write(str(kpoints**2)+" 2 2 \n")
for nkx in range(0,kpoints):
   for nky in range(0,kpoints):
      myfile.write(str(kmesh[nkx])+"  "+str(kmesh[nky])+"  0.0\n")

      myfile.write('%010.8f' % Hk[nkx,nky,0,0])
      myfile.write("  ")
      myfile.write('%010.8f' % 0.0)
      myfile.write("  ")

      myfile.write('%010.8f' % Hk[nkx,nky,0,1])
      myfile.write("  ")
      myfile.write('%010.8f' % 0.0)
      myfile.write("  ")
      myfile.write("\n")

      myfile.write('%010.8f' % Hk[nkx,nky,1,0])
      myfile.write("  ")
      myfile.write('%010.8f' % 0.0)
      myfile.write("  ")

      myfile.write('%010.8f' % Hk[nkx,nky,1,1])
      myfile.write("  ")
      myfile.write('%010.8f' % 0.0)
      myfile.write("  ")
      myfile.write("\n")

myfile.close()
```