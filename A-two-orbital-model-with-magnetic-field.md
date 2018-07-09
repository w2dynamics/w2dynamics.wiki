Here we will calculate the one-particle Green's function and the self-energy of a two orbital Hubbard model with cubic dispersion and apply magnetic field in z-direction. Then the same field is applied along x-direction. A rotation of the former of 90 degrees  around the y-axis reproduces the result of field in x-direction.

---

### The model
The multi-orbital Hubbard model in mixed momentum- real-space formulation is given by:

![](https://latex.codecogs.com/gif.latex?%5Clarge%20%5Chat%7BH%7D_%7B%5Cmathrm%7BHubbard%7D%7D%20%3D%20%5Csum_%7B%5Cvec%7Bk%7D%2C%20m%5Csigma%7D%5E%7B%5Cmathrm%7BBZ%7D%7D%20%5Cvarepsilon_%7Bm%5Csigma%7D%28%5Cvec%7Bk%7D%29%20%5Chat%7Bc%7D%5E%5Cdagger_%7B%5Cvec%7Bk%7D%2C%20m%5Csigma%7D%20%5Chat%7Bc%7D_%7B%5Cvec%7Bk%7D%2Cm%5Csigma%7D%20&plus;%20H_%7B%5Cmathrm%7Bint%7D%7D)
<!--
\hat{H}_{\mathrm{Hubbard}} = \sum_{\vec{k}, m\sigma}^{\mathrm{BZ}} \varepsilon_{m\sigma}(\vec{k}) \hat{c}^\dagger_{\vec{k}, m\sigma} \hat{c}_{\vec{k},m\sigma} + H_{\mathrm{int}}
-->

with ![](https://latex.codecogs.com/gif.latex?%5Clambda) as combined orbital and spin index.

We use a Kanamori interaction

![](https://latex.codecogs.com/gif.latex?%5Clarge%20H_%7B%5Cmathrm%7Bint%7D%7D%5E%7B%5Cmathrm%7BKanamori%7D%7D%20%3D%20U%20%5Csum_m%20%5Chat%7Bn%7D_%7Bm%5Cuparrow%7D%20%5Chat%7Bn%7D_%7Bm%5Cdownarrow%7D%20&plus;%20V%20%5Csum_%7Bm%5Cne%20m%27%7D%20%5Chat%7Bn%7D_%7Bm%5Cuparrow%7D%20%5Chat%7Bn%7D_%7Bm%27%5Cdownarrow%7D%20&plus;%20%5Cleft%28V-J%5Cright%29%20%5Csum_%7Bm%3Cm%27%2C%5Csigma%7D%20%5Chat%7Bn%7D_%7Bm%5Csigma%7D%20%5Chat%7Bn%7D_%7Bm%27%5Csigma%7D%20%5C%5C%20%5Ccolor%7Bwhite%7D....................%20%5Ccolor%7Bblack%7D&plus;%20J%20%5Csum_%7Bm%5Cne%20m%27%7D%20d_%7Bm%5Cuparrow%7D%5E%5Cdagger%20d_%7Bm%27%5Cdownarrow%7D%5E%5Cdagger%20d_%7Bm%5Cdownarrow%7D%20d_%7Bm%27%5Cuparrow%7D%20&plus;%20J%20%5Csum_%7Bm%5Cne%20m%27%7D%20d_%7Bm%5Cuparrow%7D%5E%5Cdagger%20d_%7Bm%5Cdownarrow%7D%5E%5Cdagger%20d_%7Bm%27%5Cdownarrow%7D%20d_%7Bm%27%5Cuparrow%7D)

where in the second line there are the spin-flip and pair-hopping terms.

<!--
H_{\mathrm{int}}^{\mathrm{Kanamori}} = U \sum_m \hat{n}_{m\uparrow} \hat{n}_{m\downarrow}
+ V \sum_{m\ne m'} \hat{n}_{m\uparrow} \hat{n}_{m'\downarrow}
+ \left(V-J\right) \sum_{m<m',\sigma} \hat{n}_{m\sigma} \hat{n}_{m'\sigma} \\
\color{white}.................... \color{black}+ J \sum_{m\ne m'} d_{m\uparrow}^\dagger  d_{m'\downarrow}^\dagger d_{m\downarrow} d_{m'\uparrow}
+ J \sum_{m\ne m'} d_{m\uparrow}^\dagger  d_{m\downarrow}^\dagger d_{m'\downarrow} d_{m'\uparrow}
-->

### Generating the Hamiltonian

As input we need the Hamiltonian in the *wannier90* format, i.e. on discrete points in the Brillouin zone.
We set the dispersion to that of the 2D square lattice and apply a magnetic field of 0.05 along z-direction.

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
print >> f,  kpoints**2, 4, 4
for pos,H in np.ndenumerate(Hk):
    print >> f, kmesh[pos[0]], kmesh[pos[1]], 0
    print >> f, H+field, 0, 0, 0, 0, 0, 0, 0
    print >> f, 0, 0, H+field, 0, 0, 0, 0, 0
    print >> f, 0, 0, 0, 0, H-field, 0, 0, 0
    print >> f, 0, 0, 0, 0, 0, 0, H-field, 0

f.close()
```

### The parameter-file

```ini
#Parmeters.in
[General]
DOS = ReadInSO
HkFile = hk_sz.dat
beta = 10
NAt = 1
mu = 1.75
magnetism = ferro
EPSN = 0.000
DMFTsteps = 20
FileNamePrefix = dmft_sz
fileold = asdf
readold = 0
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
Eigenbasis=1
offdiag = 0
TaudiffMax=1
```

In the [[General]] section, instead of "ReadIn" (this means spin-independent H(k)), the DOS is now set to "ReadInSO", which is a spin-dependent H(k) --> evtl skizze von hk. We set magnetism = ferro, in order not to average over spin degrees of freedom, but allow for magnetic ordering. The mixing of the old self-energy into the new one is increased from standard value of 0.5 to 0.75, since polarized calculations tend to fall into unphysical oscillating solutions [cite millis]. More mixing of the old self-energy into the new one prevents this.

In the [[QMC]] section we can leave offdiag = 0, since this run is still diagonal in spin.

We performed 20 iterations with Nmeas = 100000 on 2 cores, and following 3 iterations with higher statistics with Nmeas = 1000000 to produce the following results.

### Results

We obtain a polarized solution:

```bash
set xlabel "{/Symbol t}"
set ylabel "G({/Symbol t})"
p \
'< hgrep latest gtau -1 1 1 1' u 5:6 w lp pt 7 ps 0.5,\
'< hgrep latest gtau -1 1 1 2' u 5:6 w lp pt 7 ps 0.5,\
'< hgrep latest gtau -1 1 2 1' u 5:6 w lp pt 7 ps 0.5,\
'< hgrep latest gtau -1 1 2 2' u 5:6 w lp pt 7 ps 0.5
```

![](https://image.ibb.co/io60wo/magnz_gtau.png)

The real part of the self-energy

```bash
#plot_re.gnu
set xrange [-10:10]
set xlabel "i{/Symbol w}_n"
set ylabel "Re {/Symbol S}"
p \
'< hgrep latest siw -1 1 1 1' u 5:6 w lp pt 7 ps 0.5,\
'< hgrep latest siw -1 1 1 2' u 5:6 w lp pt 7 ps 0.5,\
'< hgrep latest siw -1 1 2 1' u 5:6 w lp pt 7 ps 0.5,\
'< hgrep latest siw -1 1 2 2' u 5:6 w lp pt 7 ps 0.5
```

![](https://image.ibb.co/eq60wo/magnz_res.png)

and the imaginary part:

```bash
#plot_im.gnu
set xrange [-10:10]
set xlabel "i{/Symbol w}_n"
set ylabel "Im {/Symbol S}"
p \
'< hgrep latest siw -1 1 1 1' u 5:7 w lp pt 7 ps 0.5,\
'< hgrep latest siw -1 1 1 2' u 5:7 w lp pt 7 ps 0.5,\
'< hgrep latest siw -1 1 2 1' u 5:7 w lp pt 7 ps 0.5,\
'< hgrep latest siw -1 1 2 2' u 5:7 w lp pt 7 ps 0.5
```

![](https://image.ibb.co/iMULwo/magnz_ims.png)