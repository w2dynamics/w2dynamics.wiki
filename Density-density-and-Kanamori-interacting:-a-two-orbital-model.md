In this tutorial we discuss how to use different interactions in *w2dynamics*. We will solve a tight-binding model of the two dimensional simple cubic lattice for density-density and Kanamori interaction.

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
### create_hk.py
import numpy as np

kpoints = 40
t=0.25

### generate non-interacting 2d Hamiltonian
kmesh = np.linspace(-1, 1, kpoints, endpoint=False)
Hk = -2*t*(np.cos(np.pi*kmesh)[None,:] + np.cos(np.pi*kmesh)[:,None])

### write hamiltonian in the wannier90 format to file
f=open('hk_sz.dat','w')

### strenght of the magnetic field
field=0.05

### header: no. of k-points, no. of wannier functions(bands), no. of bands (ignored)
### the basis of the matrix is:
### orb 1 spin up, orb 2 spin up, orb 1 spin down, orb 2 spin down
print >> f,  kpoints**2, 2, 2
for pos,H in np.ndenumerate(Hk):
    print >> f, kmesh[pos[0]], kmesh[pos[1]], 0
    print >> f, H+field, 0, 0, 0, 0, 0, 0, 0
    print >> f, 0, 0, H+field, 0, 0, 0, 0, 0
    print >> f, 0, 0, 0, 0, H-field, 0, 0, 0
    print >> f, 0, 0, 0, 0, 0, 0, H-field, 0

f.close()
```

### The parameters file

```ini
#asdf
[General]
  DOS = ReadInSO
  HkFile = hk_sz.dat
  beta = 10
  NAt = 1
  #mu = 1.75
  totdens = 2.0
  magnetism = ferro
  EPSN = 0.001
  DMFTsteps = 3
  FileNamePrefix = dmft_sz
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
  NLegMax = 20
  NLegOrder = 20
  TaudiffMax=1
```

* the density of states is now put to ```ReadInSO```, since the Hamiltonian ist spin-dependent
* magnetism is set to ```ferro```, where in contrast to ```para``` no averaging over spins is performed
* this runs seems to end up in unphysical oscillating solutions [cite millis], there fore the mixing between old and new self-energy has to be increased from the standard value ```0.5``` to ```0.75```
* a algorithm that only proposes local updates in imaginary time is used [cite shinaoka], and TaudiffMax gives the maximum imaginary time difference of operators inserted or removed