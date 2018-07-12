WORK IN PROGRESS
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

### Rotation from z-direction to x-direction

A general rotation of a spin around a axis n is given by [cite sakurai]

![](https://latex.codecogs.com/gif.latex?%5Clarge%20R_%7B%5Cvec%7Bn%7D%7D%28%5Calpha%29%20%3D%20%5Cmathrm%7Bcos%7D%28%5Calpha/2%29-i%20%5Cvec%7B%5Csigma%7D%5C%2C%20%5Cmathrm%7Bsin%7D%28%5Calpha/2%29%20%5C%5C%20%5Ccolor%7Bwhite%7D...............%20%5Ccolor%7Bblack%7D%20%3D%20%5Cbegin%7Bpmatrix%7D%20%5Cmathrm%7Bcos%7D%28%5Calpha/2%29%20-%20i%20n_z%5C%2C%20%5Cmathrm%7Bsin%7D%28%5Calpha/2%29%20%26%20%28-in_z-in_y%29%5C%2C%5Cmathrm%7Bsin%7D%28%5Calpha/2%29%20%5C%5C%20%28-in_x&plus;n_y%29%5C%2C%5Cmathrm%7Bsin%7D%28%5Calpha/2%29%20%26%20%5Cmathrm%7Bcos%7D%28%5Calpha/2%29&plus;in_z%5C%2C%5Cmathrm%7Bsin%7D%28%5Calpha/2%29%20%5Cend%7Bpmatrix%7D)

<!--
R_{\vec{n}}(\alpha) = \mathrm{cos}(\alpha/2)-i \vec{\sigma}\, \mathrm{sin}(\alpha/2) \\
\color{white}............... \color{black} = \begin{pmatrix} 
\mathrm{cos}(\alpha/2) - i n_z\, \mathrm{sin}(\alpha/2) &
(-in_z-in_y)\,\mathrm{sin}(\alpha/2) \\ 
(-in_x+n_y)\,\mathrm{sin}(\alpha/2) & 
\mathrm{cos}(\alpha/2)+in_z\,\mathrm{sin}(\alpha/2)
 \end{pmatrix}
-->

As we want to rotate 90° around the y-axis, our transform matrix is

![](https://latex.codecogs.com/gif.latex?%5Clarge%20R_%7B%5Chat%7Bn_y%7D%7D%28%5Calpha%29%20%3D%20%5Cbegin%7Bpmatrix%7D%20%5Cmathrm%7Bcos%7D%28%5Calpha/2%29%20%26%20-%5Cmathrm%7Bsin%7D%28%5Calpha/2%29%20%5C%5C%20%5Cmathrm%7Bsin%7D%28%5Calpha/2%29%20%26%20%5Cmathrm%7Bcos%7D%28%5Calpha/2%29%20%5Cend%7Bpmatrix%7D%5C%5C%20%5Ccolor%7Bwhite%7D...............%5Ccolor%7Bblack%7D%3D%5Cbegin%7Bpmatrix%7D%201/%5Csqrt%7B2%7D%20%26%20-1/%5Csqrt%7B2%7D%20%5C%5C%201/%5Csqrt%7B2%7D%20%26%201/%5Csqrt%7B2%7D%20%5Cend%7Bpmatrix%7D)

<!--
R_{\hat{n_y}}(\alpha) = 
\begin{pmatrix} 
\mathrm{cos}(\alpha/2) &
-\mathrm{sin}(\alpha/2) \\ 
\mathrm{sin}(\alpha/2) & 
\mathrm{cos}(\alpha/2)
 \end{pmatrix}\\
\color{white}...............\color{black}=\begin{pmatrix} 
1/\sqrt{2} &
-1/\sqrt{2} \\ 
1/\sqrt{2} & 
1/\sqrt{2}
 \end{pmatrix}
--> 

This is what the following script is doing with the Hamiltonian.

```python 
# imports
import h5py as hdf5
import numpy as np
import os
import glob
import sys
### here we need to add the path to the w2dynamics main directory
auxdir="/Users/andi/w2dynamics"
sys.path.insert(0,auxdir)
### in order to import the functions available in input.py
import auxiliaries.input as io

### load hamiltonian; spin_orbit=True, because the Hamiltonian
### we read, is spin-dependent
hkfile = file("hk_sz.dat")
hk, kpoints = io.read_hamiltonian(hkfile,spin_orbit=True)

print "hk.shape", hk.shape
print "kpoints.shape", kpoints.shape

### get number of k-points
Nk=kpoints.shape[0]
print "Nk", Nk

### number of d-orbitals
Nd=hk.shape[1]
print "Nd", Nd

### number of flavours
nflav=2*Nd

### reshape Hamiltonian to matrix form
hk=hk.reshape(Nk,nflav,nflav)

print "hk.shape", hk.shape

### the rotation matrix
A=np.zeros(shape=(nflav,nflav),dtype=complex)

### rotation around y-axis
A[0,0]=1.0/np.sqrt(2.0)
A[0,1]=-1.0/np.sqrt(2.0)
A[1,0]=1.0/np.sqrt(2.0)
A[1,1]=1.0/np.sqrt(2.0)

A[2,2]=1.0/np.sqrt(2.0)
A[2,3]=-1.0/np.sqrt(2.0)
A[3,2]=1.0/np.sqrt(2.0)
A[3,3]=1.0/np.sqrt(2.0)

print "A"
print A

### the new Hamiltonian
hk_rot=np.zeros_like(hk,dtype=complex)

### rotate it
for nk in range(0,Nk):
   hk_rot[nk,:,:] = np.dot(np.conjugate(np.transpose(A)),np.dot(hk[nk,:,:],A))

### a function to write a Hamiltonian to wannier90 format
def print_hamiltonian(ham,kpoints,filename):

   myfile = open(filename,'w')
   ### number of k-points
   Nk = ham.shape[0]
   ### number of flavours
   dim = ham.shape[1]
   ### write first line: number of k-points, number wannier orbitals, number of bands
   myfile.write(str(Nk)+" "+str(dim)+" "+str(dim)+"\n")

   for k in range(0,Nk):
      ### write k-point
      myfile.write(str(kpoints[k,0])+"  "+str(kpoints[k,1])+"  "+str(kpoints[k,2])+" \n")

      for i in range(0,dim):
         for j in range(0,dim):
            myfile.write('%+010.8f' % np.real(ham[k,i,j]))
            myfile.write("  ")
            myfile.write('%+10.8f' % np.imag(ham[k,i,j]))
            myfile.write("  ")
         myfile.write("\n")


### this is to transform from w2dyn-convention to wannier90 convention
### in the first, spin indices run fastest, in the latter orbitals indices
### run fastest
hk_rot=hk_rot.reshape(Nk,nflav/2,2,nflav/2,2)
hk_rot=hk_rot.transpose(0,2,1,4,3)
hk_rot=hk_rot.reshape(Nk,nflav,nflav)

### write the Hamiltonian to file
print_hamiltonian(hk_rot,kpoints,"hk_sx.dat")
```

### Running the calculation with field in x-direction

We run the calculation with the following Parameter file:

```init
### Parameters.in
[General]
DOS = ReadInSO
HkFile = hk_sx.dat
beta = 10
NAt = 1
mu = 1.75
magnetism = ferro
EPSN = 0.000
DMFTsteps = 15
FileNamePrefix = dmft_sx
fileold = asdf
readold = 0
mixing = 0.75
[Atoms]
[[1]]
Hamiltonian = Kanamori
QuantumNumbers = Nt All
Udd = 2.0
Jdd = 0.5
Vdd = 1.0
Nd = 2
[QMC]
Nwarmups = 100000
Nmeas = 100000
NCorr = 50
Niw = 1000
Ntau = 100
NLegMax = 20
NLegOrder = 20
Eigenbasis = 1
offdiag = 1
Percentage4OperatorMove = 0.005
TaudiffMax = 1
```

We run the code with this statistics on 2 cores for pre-convergence, and after that several iterations with 10-times the statistics for good results.

The changes, compared to the Parameters.in above, are:

[[General]] section
* of course we need the new Hamiltonian hk_sx.dat
* The conserved quantities of Kanamori interaction, QuantumNumbers = Nt Szt Qzt, have to be modified. In the H(k) there is now a hopping of a single electron, which also flips its spin; therefore Szt and Qzt are no longer conserved. We need to remove them, an can instead active the automatic minimization of the block-structure of the impurity Hamiltonian, namely set the QuantumNumber "All".

[[QMC]] section
* since from the hopping terms also offdiagonal hybridisation terms appear, we have to set offdiag=1
* for ergodicity, Percentage4OperatorMove = 0.005 has to be enabled (for default they are disabled), which makes now insertions and removals of 4 operators at once [cite triqs]

### The results

We plot the Greens function

```bash
### plot_gtau-full.gnu
set xlabel "{/Symbol t}"
set ylabel "G({/Symbol t})"
p \
'< hgrep latest gtau-full -2 1 1 1 1 1' u 7:8 w lp pt 7 ps 0.5,\
'< hgrep latest gtau-full -2 1 1 1 1 2' u 7:8 w lp pt 7 ps 0.5,\
'< hgrep latest gtau-full -2 1 1 2 1 1' u 7:8 w lp pt 7 ps 0.5,\
'< hgrep latest gtau-full -2 1 1 2 1 2' u 7:8 w lp pt 7 ps 0.5
```

![](https://image.ibb.co/kyryHT/magnx_gtau.png)

Compared to above, the the Greens function is now a matrix, and depends on two orbital- and spin-indices. The field in x-direction breaks no longer spin-degeneracy in z-direction, but encodes the polarisation in x-direction in offdiagonal elements in the Greens function, the hybridistation function 

```bash
set xlabel "{/Symbol t}"
set ylabel "F({/Symbol t})"
p \
'< hgrep latest ftau-full -2 1 1 1 1 1' u 7:8 w lp pt 7 ps 0.5,\
'< hgrep latest ftau-full -2 1 1 1 1 2' u 7:8 w lp pt 7 ps 0.5,\
'< hgrep latest ftau-full -2 1 1 2 1 1' u 7:8 w lp pt 7 ps 0.5,\
'< hgrep latest ftau-full -2 1 1 2 1 2' u 7:8 w lp pt 7 ps 0.5
```

![](https://image.ibb.co/nedCcT/magnx_ftau.png)

and of course also offdiagonal self-energies:

![](https://image.ibb.co/nCmjP8/magnx_res.png)

![](https://image.ibb.co/cNwOHT/magnx_ims.png)

### Rotate Greens function from z-basis into x-basis

In order to compare the two results, which have to be physically the same, we rotate the results with field in z-direction also 90° around the y-axis:

```python 
### rotate_gtau.py
### imports
import h5py as hdf5
import numpy as np
import os
import glob
import sys

### open hdf5 file and load stuff
f=hdf5.File("dmft_sz-2018-07-09-Mon-14-55-24.hdf5","r")
gtau = f["dmft-003/ineq-001/gtau/value"].value
tau = f[".axes/taubin"].value
print "gtau.shape", gtau.shape

### number of tau-points
ngtau=gtau.shape[-1]
print "ngtau", ngtau

### number of d-orbitals
Nd=gtau.shape[1]
### number of flavours
nflav=2*Nd

### brute force, make (nflav1,nflav2) matrix
### out of a (band,spin) matrix
gtau_full=np.zeros(shape=(nflav,nflav,ngtau))
gtau_full[0,0,:]=gtau[0,0,:]
gtau_full[1,1,:]=gtau[0,1,:]
gtau_full[2,2,:]=gtau[1,0,:]
gtau_full[3,3,:]=gtau[1,1,:]

gtau=gtau_full

A=np.zeros(shape=(nflav,nflav),dtype=complex)

### rotation around x-axis
A[0,0]=1.0/np.sqrt(2.0)
A[0,1]=-1.0/np.sqrt(2.0)
A[1,0]=1.0/np.sqrt(2.0)
A[1,1]=1.0/np.sqrt(2.0)

A[2,2]=1.0/np.sqrt(2.0)
A[2,3]=-1.0/np.sqrt(2.0)
A[3,2]=1.0/np.sqrt(2.0)
A[3,3]=1.0/np.sqrt(2.0)

print "A"
print A

### the new Gtaus
gtau_rot=np.zeros_like(gtau,dtype=complex)

for n in range(0,ngtau):
   gtau_rot[:,:,n] = np.dot(np.conjugate(np.transpose(A)),np.dot(gtau[:,:,n],A))

### back to w2dyn convention
gtau_rot=gtau_rot.reshape(nflav/2,2,nflav/2,2,ngtau)

### write out the stuff
for b1 in range(0,nflav/2):
   for s1 in range (0,2):
      for b2 in range(0,nflav/2):
         for s2 in range (0,2):
            filename="gtau_rot_"+str(b1+1)+str(s1+1)+str(b2+1)+str(s2+1)+".dat"
            data=np.column_stack((tau,np.real(gtau_rot[b1,s1,b2,s2,:]),np.imag(gtau_rot[b1,s1,b2,s2,:])))
            np.savetxt(filename,data)
```

and find them to be compatible with each other:

![](https://image.ibb.co/b2PDj8/magnx_rotated_gtau.png)

![](https://image.ibb.co/gkSYj8/magnx_resiw.png)

![](https://image.ibb.co/ngdjro/magnx_imsiw.png)