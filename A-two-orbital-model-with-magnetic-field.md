Here we will calculate the one-particle Green's function and the self-energy of a two orbital model with magnetic field in z-direction. Then the same field is applied along x-direction. A rotation of the former of 90 degrees  around the y-axis reproduces the result of field in x-direction.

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