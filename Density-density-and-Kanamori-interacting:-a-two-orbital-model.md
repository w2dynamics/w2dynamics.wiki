In this tutorial we discuss how to use different interactions in *w2dynamics*. We will solve the tight-binding model of Phys. Rev. B **82**, 235123 for density-density and Kanamori interaction, and also calculate spectral functions.

---

### The model
The multi-orbital Hubbard model in mixed momentum- real-space formulation is given by:

![](https://latex.codecogs.com/gif.latex?%5Clarge%20%5Chat%7BH%7D_%7B%5Cmathrm%7BHubbard%7D%7D%20%3D%20%5Csum_%7B%5Cvec%7Bk%7D%2C%20m%5Csigma%7D%5E%7B%5Cmathrm%7BBZ%7D%7D%20%5Cvarepsilon_%7Bm%5Csigma%7D%28%5Cvec%7Bk%7D%29%20%5Chat%7Bc%7D%5E%5Cdagger_%7B%5Cvec%7Bk%7D%2C%20m%5Csigma%7D%20%5Chat%7Bc%7D_%7B%5Cvec%7Bk%7D%2Cm%5Csigma%7D%20&plus;%20H_%7B%5Cmathrm%7Bint%7D%7D)
<!--
\hat{H}_{\mathrm{Hubbard}} = \sum_{\vec{k}, m\sigma}^{\mathrm{BZ}} \varepsilon_{m\sigma}(\vec{k}) \hat{c}^\dagger_{\vec{k}, m\sigma} \hat{c}_{\vec{k},m\sigma} + H_{\mathrm{int}}
-->

with ![](https://latex.codecogs.com/gif.latex?%5Clambda) as combined orbital and spin index.

With the density-density approximation, the interaction Hamiltonian looks like

![](https://latex.codecogs.com/gif.latex?%5Clarge%20H_%7B%5Cmathrm%7Bint%7D%7D%5E%7B%5Cmathrm%7Bdensity-density%7D%7D%20%3D%20U%20%5Csum_m%20%5Chat%7Bn%7D_%7Bm%5Cuparrow%7D%20%5Chat%7Bn%7D_%7Bm%5Cdownarrow%7D%20&plus;%20V%20%5Csum_%7Bm%5Cne%20m%27%7D%20%5Chat%7Bn%7D_%7Bm%5Cuparrow%7D%20%5Chat%7Bn%7D_%7Bm%27%5Cdownarrow%7D%20&plus;%20%5Cleft%28V-J%5Cright%29%20%5Csum_%7Bm%3Cm%27%2C%5Csigma%7D%20%5Chat%7Bn%7D_%7Bm%5Csigma%7D%20%5Chat%7Bn%7D_%7Bm%27%5Csigma%7D)

The first term describes the interaction within one orbital, the second term the interaction of two electrons that occupy two different orbitals and opposite spin, the third term describes the inter-orbital interaction with parallel spin (Hund's rule). 

<!--
H_{\mathrm{int}}^{\mathrm{density-density}} = U \sum_m \hat{n}_{m\uparrow} \hat{n}_{m\downarrow}
+ V \sum_{m\ne m'} \hat{n}_{m\uparrow} \hat{n}_{m'\downarrow}
+ \left(V-J\right) \sum_{m<m',\sigma} \hat{n}_{m\sigma} \hat{n}_{m'\sigma}
-->

whereas for Kanamori interaction

![](https://latex.codecogs.com/gif.latex?%5Clarge%20H_%7B%5Cmathrm%7Bint%7D%7D%5E%7B%5Cmathrm%7BKanamori%7D%7D%20%3D%20U%20%5Csum_m%20%5Chat%7Bn%7D_%7Bm%5Cuparrow%7D%20%5Chat%7Bn%7D_%7Bm%5Cdownarrow%7D%20&plus;%20V%20%5Csum_%7Bm%5Cne%20m%27%7D%20%5Chat%7Bn%7D_%7Bm%5Cuparrow%7D%20%5Chat%7Bn%7D_%7Bm%27%5Cdownarrow%7D%20&plus;%20%5Cleft%28V-J%5Cright%29%20%5Csum_%7Bm%3Cm%27%2C%5Csigma%7D%20%5Chat%7Bn%7D_%7Bm%5Csigma%7D%20%5Chat%7Bn%7D_%7Bm%27%5Csigma%7D%20%5C%5C%20%5Ccolor%7Bwhite%7D....................%20%5Ccolor%7Bblack%7D&plus;%20J%20%5Csum_%7Bm%5Cne%20m%27%7D%20d_%7Bm%5Cuparrow%7D%5E%5Cdagger%20d_%7Bm%27%5Cdownarrow%7D%5E%5Cdagger%20d_%7Bm%5Cdownarrow%7D%20d_%7Bm%27%5Cuparrow%7D%20&plus;%20J%20%5Csum_%7Bm%5Cne%20m%27%7D%20d_%7Bm%5Cuparrow%7D%5E%5Cdagger%20d_%7Bm%5Cdownarrow%7D%5E%5Cdagger%20d_%7Bm%27%5Cdownarrow%7D%20d_%7Bm%27%5Cuparrow%7D)

In the second line there are the spin-flip and pair-hopping terms.

<!--
H_{\mathrm{int}}^{\mathrm{Kanamori}} = U \sum_m \hat{n}_{m\uparrow} \hat{n}_{m\downarrow}
+ V \sum_{m\ne m'} \hat{n}_{m\uparrow} \hat{n}_{m'\downarrow}
+ \left(V-J\right) \sum_{m<m',\sigma} \hat{n}_{m\sigma} \hat{n}_{m'\sigma} \\
\color{white}.................... \color{black}+ J \sum_{m\ne m'} d_{m\uparrow}^\dagger  d_{m'\downarrow}^\dagger d_{m\downarrow} d_{m'\uparrow}
+ J \sum_{m\ne m'} d_{m\uparrow}^\dagger  d_{m\downarrow}^\dagger d_{m'\downarrow} d_{m'\uparrow}
-->

### Generating the Hamiltonian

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