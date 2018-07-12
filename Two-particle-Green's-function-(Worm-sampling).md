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
import numpy as np

kpoints = 40
t=0.25

### generate non-interacting 2d Hamiltonian
kmesh = np.linspace(-1, 1, kpoints, endpoint=False)
Hk = -2*t*(np.cos(np.pi*kmesh)[None,:] + np.cos(np.pi*kmesh)[:,None])

### write hamiltonian in the wannier90 format to file
f=open('hk_3orb','w')

### header: no. of k-points, no. of wannier functions(bands), no. of bands (ignored)
print >> f,  kpoints**2, 3, 3
for pos,H in np.ndenumerate(Hk):
    print >> f, kmesh[pos[0]], kmesh[pos[1]], 0
    print >> f, H, 0, 0, 0, 0, 0
    print >> f, 0, 0, H, 0, 0, 0
    print >> f, 0, 0, 0, 0, H, 0
f.close()
```

### Component sampling

Before defining the parameters file it makes sense to review the theory of worm sampling somewhat.

Worm sampling allows for sampling individual flavor-components of the two-particle Green's function in a very simple fashion.

While in traditional worm sampling, different components of the two-particle Green's function (red and blue squared operators in left figure) are sampled during a single Monte Carlo run, in component sampling the Monte Carlo runs are divided into parts (right figure). This gives us the freedom to choose which components we are actually interested in. In case one is interested in certain flavor-components only or one is capable of exploiting certain symmetries this approach is more convenient. 

![component_sampling](https://image.ibb.co/n4pYNT/component_sampling.png)

### The parameters file

In the following we assume a single-shot calculation of the multi-orbital two-particle Green's function for simplicity. More often than not it makes sense to converge a DMFT calculation beforehand and then following the procedure for calculating the two-particle Green's function demonstrated here.

```ini
[General]
  DOS = ReadIn
  HkFile = hk_3orb
  beta = 20
  NAt = 1
  mu = 1.75
  magnetism = para
  DMFTsteps = 0
  StatisticSteps = 0
  WormSteps = 1
  FileNamePrefix = 2p

[Atoms]
[[1]]
  Hamiltonian = Kanamori
  QuantumNumbers = Nt Szt Qzt
  Udd = 2.0
  Jdd = 0.5
  Vdd = 1.0
  Nd = 3

[QMC]
  Eigenbasis            = 1
  Nwarmups              = 3e7
  Nmeas                 = 2e6
  NCorr                 = 50
  Ntau                  = 1000
  Niw                   = 2000

  PercentageWormInsert  = 0.3                # worm insertion proposal
  PercentageWormReplace = 0.1                # worm replacement proposal

  WormEta               = 1                  # initial balancing factor
  WormSearchEta         = 1                  # activate automatic balancing
  Nwarmups2Plus         = 3e5                # warmup steps for balancing

  WormMeasG4iw          = 1                  # enable two-particle measurement
  FourPnt               = 8                  # enable two-particle measurement
  WormPHConvention      = 1                  # set PH convention

  N4iwf                 = 60                 # ferimionic frequencies 2*N4iwf
  N4iwb                 = 60                 # bosonic frequencies 2*N4iwb+1

  WormComponents        = 1 #, 8, 15, 22, 29, 36, 43, 57, 71, 75, 82, 85, 92, 117, 127, 149, 156, 169, 176, 191, 211, 218, 232, 246, 253, 260, 267, 274, 281, 288, 292, 302, 327, 334, 337, 344, 366, 386, 401, 408, 421, 428, 435, 442, 445, 452, 477, 487, 505, 512, 519, 526, 533, 540, 547, 561, 575, 593, 600, 603, 610, 635, 645, 652, 662, 687, 694, 697, 704, 722, 736, 750, 757, 764, 771, 778, 785, 792, 810, 820, 845, 852, 855, 862, 869, 876, 889, 896, 911, 931, 953, 960, 963, 970, 995, 1005, 1009, 1016, 1023, 1030, 1037, 1044, 1051, 1065, 1079, 1086, 1106, 1121, 1128, 1141, 1148, 1170, 1180, 1205, 1212, 1215, 1222, 1226, 1240, 1254, 1261, 1268, 1275, 1282, 1289, 1296 # non-vanishing components in three-orbital model with Kanamori
```