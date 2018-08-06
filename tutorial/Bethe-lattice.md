In this tutorial demonstrates the basic usage of *w2dynamics*. We will calculate the one-particle Green's function, the self-energy and orbital occupations of the one-orbital Bethe lattice in infinite dimensions.

---

### The model

The single-orbital Hubbard model in mixed momentum- real-space formulation is given by:

![](https://latex.codecogs.com/gif.latex?%5Clarge%20%5Chat%7BH%7D_%7B%5Cmathrm%7Bhubbard%7D%7D%20%3D%20%5Csum_%7Bk%20%5Csigma%7D%5E%7B%5Cmathrm%7BBZ%7D%7D%20%5Cvarepsilon_%7B%5Cvec%7Bk%7D%7D%20%5Chat%7Bc%7D%5E%5Cdagger_%7B%5Cvec%7Bk%7D%20%5Csigma%7D%20%5Chat%7Bc%7D_%7B%5Cvec%7Bk%7D%20%5Csigma%7D%20&plus;%20%5Csum_%7Bi%7D%5EN%20U%20%5Chat%7Bn%7D_%7Bi%5Cuparrow%7D%20%5Chat%7Bn%7D_%7Bi%5Cdownarrow%7D)
<!--
\hat{H}_{\mathrm{hubbard}} = \sum_{k \sigma}^{\mathrm{BZ}} \varepsilon_{\vec{k}} \hat{c}^\dagger_{\vec{k} \sigma} \hat{c}_{\vec{k} \sigma} + \sum_{i}^N U \hat{n}_{i\uparrow} \hat{n}_{i\downarrow}
-->

where ![](https://latex.codecogs.com/gif.latex?%5Chat%7Bc%7D%5E%7B%28%5Cdagger%29%7D_%7B%5Cvec%7Bk%7D%20%5Csigma%7D) is the annihilation (creation) operator for momentum ![](https://latex.codecogs.com/gif.latex?%5Cvec%7Bk%7D) and spin ![](https://latex.codecogs.com/gif.latex?%5Csigma) and ![](https://latex.codecogs.com/gif.latex?%5Chat%7Bn%7D_%7Bi%2C%5Csigma%7D%3D%5Chat%7Bc%7D%5E%5Cdagger_%7Bi%20%5Csigma%7D%20%5Chat%7Bc%7D_%7Bi%20%5Csigma%7D) is the density operator at site ![](https://latex.codecogs.com/gif.latex?i).  Further ![](https://latex.codecogs.com/gif.latex?U) is the Coulomb repulsion.


The dispersion relation for the Bethe-lattice in infinite dimensions is given by:

![](https://latex.codecogs.com/gif.latex?%5Clarge%20%5Crho_%7B%5Cmathrm%7BBethe%7D%7D%28%5Cepsilon%29%20%3D%20%5Cfrac%7B2%7D%7B%5Cpi%20D%7D%20%5Csqrt%7B1%20-%20%28%5Cepsilon/D%29%5E2%7D)
<!--
Einstellungen: gif, Latin Modern, 12 pt
\rho_{\mathrm{Bethe}}(\epsilon) = \frac{2}{\pi D} \sqrt{1 - (\epsilon/D)^2}
-->

with half-bandwidth ![](https://latex.codecogs.com/gif.latex?D).


---

### The calculation

The Parameters.in file for the DMFT iterations may have the following form (relative order of parameters within groups is not relevant):

```ini
[General]
  DOS = Bethe                   # parse the hamiltonian defined previously
  half-bandwidth = 2.,          # half bandwidth of Bethe DOS
  beta = 50                     # inverse temperature
  NAt = 1                       # no. of atoms; identical to [Atoms] subsections
  mu = 1.0                      # chemical potential
  EPSN = 0.0                    # chemical potential search, 0-> disabled
  DMFTsteps = 2                 # no. of DMFT steps
  magnetism = para              # paramagnetic calculation
  mixing = 0.5                  # mixing of old and new self-energy; 0 means 100% of the new self energy
  FileNamePrefix = U_0.0        # output filename, time stamp appended
  fileold = asdf                # filename of hdf5-file a calculation is continued
  readold = 0                   # iteration where run is continued; 0 -> new run, -1 -> last run
```
```ini
[Atoms]
[[1]]
  Nd = 1
  Hamiltonian = Density         # local interaction (Density,Kanamori,Coulomb)
  Udd = 2.0                     # intra-orbital Coulomb U
  Jdd = 0.0                     # Hund coupling J
  Vdd = 0.0                     # inter-orbital Coulomb V
  QuantumNumbers = Nt Szt Azt   # conserved quantities; Nt = number of electrons, 
                                # Szt = spin in z-direction, Azt = density per spin-orbital
```
```ini
[QMC]
  Nwarmups = 100000               # no. of thermalisation steps before measurement
  Nmeas = 100000                  # no. of measurement steps
  NCorr = 30                      # auto-correlation estimate
  PercentageGlobalMove = 0.005    # share of global updates
  Ntau = 50                       # no. of imaginary-time bins for the 1P GF
  Nftau = 2002                    # no. of imaginary-time points for the hybridisation function
  Niw = 1000                      # no. of positive Matsubara frequencies for the 1P GF; note that Nftau > 2*Niw
  NLegMax = 30                    # no. of Legendre coefficient for the 1P GF
  NLegOrder = 30                  # no. of Legendre coefficient for the 1P GF used in DMFT loop
```

Here a calculation with fixed chemical potential is performed (EPSN=0.0 and mu=1.0). We use the relation for half-filling for symmetric denisty of states: 

![](https://latex.codecogs.com/png.latex?%5Cmu_%7B%5Cmathrm%7BHF%7D%7D%3D%282%20N_%7B%5Cmathrm%7Borb%7D%7D-1%29%20%5Cfrac%7B1%7D%7B2%7D%20U%20-%20%28N_%7B%5Cmathrm%7Borb%7D%7D-1%29%5Cfrac%7B5%7D%7B2%7D%20J)

For one orbital this simplifies to ![](https://latex.codecogs.com/png.latex?%5Csmall%20%5Cmu_%7B%5Cmathrm%7BHF%7D%7D%3DU/2).

<!--
\mu_{\mathrm{HF}}=(2 N_{\mathrm{orb}}-1) \frac{1}{2} U - (N_{\mathrm{orb}}-1)\frac{5}{2} J
-->

In order to profit from the trivial parallelization of Monte Carlo, we execute *w2dynamics* on several cores/nodes:
```bash
mpirun -np 4 DMFT.py
```

---

### Checking for convergence

The first thing to to is to check, if the calculation has converged. Therefore we look at the chemical potential (in this case it is fixed), the number of electrons in the system, and the self-energy.

```
hgrep latest mu
```
```bash
#U_2.0-2018-05-23-Wed-15-27-48.hdf5 mu
#iter             value
dmft-001              1
dmft-002              1
dmft-003              1
dmft-004              1
dmft-005              1
dmft-006              1
dmft-007              1
dmft-008              1
dmft-009              1
dmft-010              1
finish                1
```

```
hgrep latest imp-electrons
```
```
#U_2.0-2018-05-23-Wed-15-27-48.hdf5 imp-electrons
#iter    ineq          value         error
dmft-001    1       0.918415    0.00214956
dmft-002    1       0.952225    0.00231566
dmft-003    1       0.978965    0.00371206
dmft-004    1        0.98593    0.00223256
dmft-005    1       0.993715    0.00242058
dmft-006    1        0.99961    0.00221964
dmft-007    1       0.998935    0.00290226
dmft-008    1        1.00429    0.00147018
dmft-009    1        1.00303    0.00286178
dmft-010    1       0.998715    0.00117463
```

Plot the last three iterations of the real and imaginary part of the self-energy with a gnuplot script 

```
# plot_siw.gnu
set xrange [-10:10]
set xlabel "iw_n"
set ylabel "{/Symbol S}"
p \
'< hgrep latest siw 8 1 1 1' u 5:6 w l lw 3,\
'< hgrep latest siw 9 1 1 1' u 5:6 w l lw 3,\
'< hgrep latest siw 10 1 1 1' u 5:6 w l lw 3,\
'< hgrep latest siw 8 1 1 1' u 5:7 w l lw 3,\
'< hgrep latest siw 9 1 1 1' u 5:7 w l lw 3,\
'< hgrep latest siw 10 1 1 1' u 5:7 w l lw 3
```

called by

```
gnuplot --persist plot_siw.gnu
```

![](https://image.ibb.co/eU61ao/bethe_1.png)

---

### Comment on autocorrelation and thermalisation

Like any Monte Carlo procedure along a Markov chain, CT-HYB is subject to autocorrelation. As many measurements in CT-HYB are expensive, one would like to measure only un-correlated samples. Measuring the autocorrelation time is also complicated and expensive, therefore we usually take the average “renewal time” of the trace ![](https://latex.codecogs.com/gif.latex?%5Cleft%3C%20k%20%5Cright%3E%20/%20R_%7B%5Cmathrm%7Brem%7D%7D), where ![](https://latex.codecogs.com/gif.latex?%5Cleft%3C%20k%20%5Cright%3E) is the mean expansion order and ![](https://latex.codecogs.com/gif.latex?R_%7B%5Cmathrm%7Brem%7D%7D) is the acceptance rate of removing an operator pair.

We get the mean expansion order

```
# plot_hist.gnu
set xrange [0:50]
p \
'< hgrep latest hist-glob 10 1' u 3:4 w lp pt 7 ps 0.5
```

![](https://image.ibb.co/mOA43T/bethe_3_hist.png)

and the acceptance rate of insertion or removal steps:

```bash
hgrep latest accept-ins 10
```
```
dmft-010    1     1       0.211034   6.64152e-05
dmft-010    1     2            nan           nan
dmft-010    1     3            nan           nan
dmft-010    1     4            nan           nan
dmft-010    1     5            nan           nan
```

This gives a renewal time of 13/0.21=62 Monte Carlo steps. The initial setting of the NCorr=30 parameter has the same order of magnitude and therefore is ok.

Each CTHYB run starts from a zero-configuration, i.e. the atomic limit. Therefore a certain amount of initial configurations has to be discarded. We set this number of thermalization steps to some 10-100 times of Ncorr. 

In some cases (close to 2nd order phase transitions or very low temperatures) these estimates can be very bad!
Setting Ncorr badly only results in lower performance (measuring too often, or discarding good samples), but a too low number of Nwarmups can lead to wrong results, since un-thermalized samples are measured.
For extreme cases the number of thermalization steps has to be checked very carefull, e.g. by observing observables over time = Monte Carlo steps. 

This careful check can be switched on by setting Gtau_mid_step=1 in the [[[[QMC]]]] section. Then a new observable gtau-mid-step appears, which is the average of the Greens function in the intervall ![](https://latex.codecogs.com/gif.latex?%5Ctau%20%5Cin%20%5B0.4%20%5Cbeta%2C%200.6%20%5Cbeta%5D).

![](https://image.ibb.co/gAaSYz/bethe_inmeas.png)

It shows that there is no trend visible over time, i.e. the runs was correctly thermalized.

---

### Mott transition

When increasing the interaction parameter U, and setting the chemical potential to the half-filling condition ![](https://latex.codecogs.com/gif.latex?%5Cmu%3DU/2), we observe the Mott transition.

![](https://image.ibb.co/d4Rsq8/bethe_4_gtau.png)

![](https://image.ibb.co/h2doV8/bethe_5_siw.png)