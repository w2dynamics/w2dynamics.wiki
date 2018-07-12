WORK IN PROGRESS
In this tutorial the two-particle Green's function for the three-orbital Hubbard model is calculated using *w2dynamics* and worm sampling.

---

### The model

Similar to one of the previous [tutorials](https://github.com/w2dynamics/w2dynamics/wiki/Density-density-and-Kanamori-interacting:-a-two-orbital-model), we start with a Hubbard Hamiltonian with Kanamori interaction

![](https://latex.codecogs.com/gif.latex?%5Clarge%20H_%7B%5Cmathrm%7Bint%7D%7D%5E%7B%5Cmathrm%7BKanamori%7D%7D%20%3D%20U%20%5Csum_m%20%5Chat%7Bn%7D_%7Bm%5Cuparrow%7D%20%5Chat%7Bn%7D_%7Bm%5Cdownarrow%7D%20&plus;%20V%20%5Csum_%7Bm%5Cne%20m%27%7D%20%5Chat%7Bn%7D_%7Bm%5Cuparrow%7D%20%5Chat%7Bn%7D_%7Bm%27%5Cdownarrow%7D%20&plus;%20%5Cleft%28V-J%5Cright%29%20%5Csum_%7Bm%3Cm%27%2C%5Csigma%7D%20%5Chat%7Bn%7D_%7Bm%5Csigma%7D%20%5Chat%7Bn%7D_%7Bm%27%5Csigma%7D%20%5C%5C%20%5Ccolor%7Bwhite%7D....................%20%5Ccolor%7Bblack%7D&plus;%20J%20%5Csum_%7Bm%5Cne%20m%27%7D%20d_%7Bm%5Cuparrow%7D%5E%5Cdagger%20d_%7Bm%27%5Cdownarrow%7D%5E%5Cdagger%20d_%7Bm%5Cdownarrow%7D%20d_%7Bm%27%5Cuparrow%7D%20&plus;%20J%20%5Csum_%7Bm%5Cne%20m%27%7D%20d_%7Bm%5Cuparrow%7D%5E%5Cdagger%20d_%7Bm%5Cdownarrow%7D%5E%5Cdagger%20d_%7Bm%27%5Cdownarrow%7D%20d_%7Bm%27%5Cuparrow%7D)

In the second line there are the spin-flip and pair-hopping terms.

<!--
H_{\mathrm{int}}^{\mathrm{Kanamori}} = U \sum_m \hat{n}_{m\uparrow} \hat{n}_{m\downarrow}
+ V \sum_{m\ne m'} \hat{n}_{m\uparrow} \hat{n}_{m'\downarrow}
+ \left(V-J\right) \sum_{m<m',\sigma} \hat{n}_{m\sigma} \hat{n}_{m'\sigma} \\
\color{white}.................... \color{black}+ J \sum_{m\ne m'} d_{m\uparrow}^\dagger  d_{m'\downarrow}^\dagger d_{m\downarrow} d_{m'\uparrow}
+ J \sum_{m\ne m'} d_{m\uparrow}^\dagger  d_{m\downarrow}^\dagger d_{m'\downarrow} d_{m'\uparrow}
-->

### Generating the non-interacting Hamiltonian

As input we need the Hamiltonian in the *wannier90* format, i.e. on discrete points in the Brillouin zone.

```python
### create_hk.py
import numpy as np

kpoints = 40
t=0.25

### generate non-interacting 2d Hamiltonian
kmesh = np.linspace(-1, 1, kpoints, endpoint=False)
Hk = -2*t*(np.cos(np.pi*kmesh)[None,:] + np.cos(np.pi*kmesh)[:,None])

### write hamiltonian in the wannier90 format to file
f=open('hk_3orb','w')

### strenght of the magnetic field
field=0.05

### header: no. of k-points, no. of wannier functions(bands), no. of bands (ignored)
### the basis of the matrix is:
### orb 1 spin up, orb 2 spin up, orb 1 spin down, orb 2 spin down
print >> f,  kpoints**2, 4, 4
for pos,H in np.ndenumerate(Hk):
    print >> f, kmesh[pos[0]], kmesh[pos[1]], 0
    print >> f, H, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
    print >> f, 0, 0, H, 0, 0, 0, 0, 0, 0, 0, 0, 0
    print >> f, 0, 0, 0, 0, H, 0, 0, 0, 0, 0, 0, 0
    print >> f, 0, 0, 0, 0, 0, 0, H, 0, 0, 0, 0, 0
    print >> f, 0, 0, 0, 0, 0, 0, 0, 0, H, 0, 0, 0
    print >> f, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, H, 0
f.close()
```

### The parameters file

```ini
[General]
  DOS = ReadInSO
  HkFile = hk_3orb.dat
  beta = 10
  NAt = 1
  mu = 1.75
  magnetism = para
  DMFTsteps = 3
  FileNamePrefix = 2p
  fileold = dmft_sz-2018-07-01-Sun-15-09-45.hdf5
  readold = 10
  mixing = 0.75
[Atoms]
[[1]]
  Hamiltonian = Kanamori
  QuantumNumbers = Nt Szt Qzt
  Udd = 2.0
  Jdd = 0.5
  Vdd = 1.0
  Nd = 2
[QMC]
  Nwarmups = 200000
  Nmeas = 100000
  NCorr = 50
  Niw = 1000
  Ntau = 100
```