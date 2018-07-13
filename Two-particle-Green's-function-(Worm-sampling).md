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

For component sampling it makes sense to define flavor-mappings from band-spin patterns to a single index, i.e.:

![](https://latex.codecogs.com/gif.latex?\large&space;G^{(2)}_{b_1&space;\sigma_1,&space;b_2&space;\sigma_2,&space;b_3&space;\sigma_3,&space;b_4&space;\sigma_4}&space;&\rightarrow&space;G^{(2)}_{i})

For the implementation of the flavor-mappings we can use existing functions of the w2dynamics package (located in the auxiliaries folder of the source directory). Here we show how to calculate the mappings from index to patterns (and vice-versa) for the two-particle Green's function in the three-orbital case:

```python
from auxiliaries import compoundIndex as ci

# convert index to spin-band pattern for 4 operators
# and a single orbital/band
nbands = 3; noper = 4 

print "Component → Group \n"

for index in xrange(1,(2*nbands)**noper+1):
    #index to pattern and pattern to index
    bs,b,s = ci.index2component_general(nbands,noper,index)
    index_back = ci.component2index_general(nbands, noper, b, s)
    print "G%d%d%d%d → %d" % (s[0],s[1],s[2],s[3],index)
```

Which produces all possible flavor mappings:

G00,00,00,00 → 1  
G00,00,00,01 → 2  
...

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
  Nmeas                 = 3e6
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

The parameter "Nwarmups2Plus" determines the number of steps taken during the rebalancing of the worm space relative to partition function space ("WormSearchEta=1") in order to determine a reasonable WormEta. "Nwarmups2Plus" must be set alongside "Nwarmups", but may be chosen smaller.


Towards the end of the parameter file we have defined to only measure the first flavor-component of the two-particle Green's function with the parameter "WormComponents". Additionally, all further non-vanishing components (valid for the three-orbital Hubbard model with Kanamori interaction) are supplied as a comment.  
  
If the actual non-vanishing components are not known in the beginning, one may completely omit the parameter "WormComponents". In this case the code attempts to sample all (2*nbands)**4 -> 1296 components, only storing the non-vanishing contributions.  

### Output

After the calculation has terminated one should carefully check the output.

The hdf5-output file for component sampling has a somewhat different structure than other output files generated with *w2dynamics*. This is because only storing non-vanishing components of the two-particle Green's function implicitly introduces a sparse storage structure. More so, the *hgrep* tool is rather limited with respect to two-particle quantities. Thus, we again consider *h5py* and *matplotlib* to illustrate the file structure and generate sample output.

```python
import h5py

f=h5py.File("2p-2018-07-12-Thu-16-18-48.hdf5","r")
g4=f["worm-001/ineq-001/g4iw-worm/00001/value"].value
```

We extract the measured component of the two-particle Green's function from the hdf5-output
by supplying the corresponding path (in case this is unknown one can navigate the hdf5 file using f[*path*].items() to list the groups contained for the relative path).

We can then plot a slice of the measured quantity with *matplotlib*:
```python
import numpy as np
from matplotlib import pyplot as plt 

plt.pcolormesh(g4[:,:,g4.shape[-1]//2].real)
plt.show()
```

![3orb_slice](https://image.ibb.co/nDR21o/vertex_3orb.png)

---

Other worm estimators, such as the equal-time estimators for the two-particle Green's function or the equation of motion for the self-energy (i.e. improved estimators) can be measured in a similar way by replacing "WormMeasG4iw" with the corresponding estimator flags in the parameter file.