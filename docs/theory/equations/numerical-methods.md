---
icon: function
---

# Numerical Methods

**Cerisse** has implemented several numerical methods within the finite volume framework. While most of these methods are designed for high-speed flows, not all are limited to such cases. The method discussed here specifically addresses the Euler (convective) term of the equations. In compressible flows, high-frequency noise can accumulate when physical scales are not adequately resolved, especially near discontinuities. To mitigate this, many methods either directly filter or dissipate the noise, or use upwind-type stencils that indirectly introduce dissipation. It is important to note that no perfect numerical scheme exists; a compromise must be made between accuracy, speed, and stability. In the sections below, a brief overview of the rationale behind the numerical methods is provided. This description is not exhaustive, and the reader is encouraged to refer to the original papers for a more comprehensive explanation.

## HLLC Riemann Solver

Cerisse employs the Harten-Lax-van Leer Contact (HLLC) solver, developed by [Toro et al. (1994)](numerical-methods.md#references). The HLLC solver enhances approximate Riemann Solvers by incorporating the intermediate contact wave, a feature that is crucial for modelling reactive flows applications.

<figure><img src="../../.gitbook/assets/rieman.jpg" alt=""><figcaption><p>Scheme of the HLLC Riemann Solver with three waves propagating ar speed SL, SM and SR.<br>Two acoustic waves and one contact. The waves separate four constant states <span class="math">U_L</span> , <span class="math">U_L^\ast</span>, <span class="math">U_R^\ast</span>, <span class="math">U_R</span></p></figcaption></figure>

The value of $$U_{RP}$$ in the interface depends on the wave-speeds

$$
U_{RP} =
\begin{cases}
U_L       & \text{if } S_L > 0 \\
U_L^*     & \text{if } S_L \leq 0 < S_M \\
U_R^*     & \text{if } S_M \leq 0 \leq S_R \\
U_R       & \text{if } S_R < 0
\end{cases}
$$

The outer states use the physical flux $$F(U_K)$$. For an intermediate state on side $$K=L,R$$, the flux follows from the jump condition across the corresponding outer wave:

$$
F_K^*=F(U_K)+S_K(U_K^*-U_K).
$$

### The Average State

Assuming the sonic waves speeds, $$S_L$$ and $$S_R$$ are known, we need $$S_M$$ to estimate the intermediate average states $$U^\ast$$. The normal velocity and the pressure do not change across a contact discontinuity (mechanical equilibrium) and therefore the normal velocity is the contact wave speed

$$
S_M=u_l^{\ast}=u_r^{\ast}=u^{\ast}
$$

and the pressure

$$
p_l^{\ast}=p_r^{\ast}=p^{\ast}
$$

where $$q = u$$  the velocity _normal_ to the discontinuity. The region between the sonic waves has constant pressure $$p^{\ast}$$ and normal velocity $$u^{\ast}$$. To calculate the value of the contact wave speed, the Euler equations across the Riemann fan should be solved, resulting in

$$
S_M = \frac{\rho_r q_r(S_R - q_r)-\rho_l q_l(S_L - q_l) + p_l - p_r}{\rho_r (S_R - q_r)-\rho_l (S_L - q_l)}
$$

From the contact wave speed, the Rankine-Hugoniot conditions are applied to each acoustic wave to find the average state. In the left wave, the jump relations are:

$$
F_L^\ast - F_L = S_L (U_L^\ast - U_L)
$$

The density of the intermediate left state is:

$$
\rho_l^\ast = \rho_l \frac{S_L - q_l}{S_L - S_M }
$$

and solutions to the intermediate-left state (in conserved variables)

$$
(\rho u)_l^{\ast} = \frac{(S_L-q_l)\rho u_l +(p^{\ast}- p_l)}{S_L-S_M}
$$

and

$$
e_l^{\ast} = \frac{(S_L-q_l)\rho E_l -p_lq_l+p^{\ast}S_M}{S_L-S_M}
$$

The procedure to compute the intermediate-right state solution is analogous, but applying the Rankine-Hugoniot condition in the right sonic wave, that is interchanging the subscripts $$l$$ or $$L$$ to $$r$$ and $$R$$, respectively. in previous equations. From the two intermediate states the flux may be obtained and replaced in the numerical scheme. The first-order scheme is

$$
F_{i+1/2}= F(U_{RP})
$$

### The Sonic Wave Speed Estimates

To compute the intermediate states the sonic wave speeds ($$S_L,S_R$$) are needed. Following [Batten et al. (1997)](numerical-methods.md#references), the wave speeds can be obtained from

$$
S_L = \min(q_l - c_l, \tilde{q} - \tilde{c})
$$

and

$$
S_R = \min(q_r + c_r, \tilde{q} + \tilde{c})
$$

where $$\tilde{q}=\tilde{u} n_x+\tilde{v} n_y +\tilde{w} n_z$$ and the average state is defined by

$$
\tilde{u}=\frac{(u_l+r_{\rho} u_r)}{(1+r_{\rho})}
$$

$$
\tilde{H}=\frac{(H_l+r_{\rho} H_r)}{(1+r_{\rho})}
$$

and

$$
\tilde{H}=C_p \tilde{T} + \frac{1}{2} \left( \tilde{u}^2+\tilde{v}^2+\tilde{w}^2 \right)
$$

where $$r_{\rho}$$ is the ratio of densities

$$
r_{\rho}=\sqrt{\rho_r/\rho_l}
$$

### High order extension

HLLC takes two states at each face and returns one numerical flux. At $$x_{i+1/2}$$, the reconstruction supplies the left state from cell $$i$$ and the right state from cell $$i+1$$. Piecewise-constant (Godunov) reconstruction uses the adjacent cell states directly and gives first-order spatial accuracy. Piecewise-linear reconstruction gives second-order face states in smooth regions. WENO and TENO use wider stencils to improve the face-state approximation.

For a uniform one-dimensional grid, the convective update is

$$
\frac{\mathrm{d}U_i}{\mathrm{d}t}
=-\frac{\widehat F_{i+1/2}-\widehat F_{i-1/2}}{\Delta x},
\qquad
\widehat F_{i+1/2}=\mathcal F_{\mathrm{HLLC}}(U_L,U_R).
$$

The same face flux enters the updates of the two neighbouring cells with opposite signs. This makes the convective update conservative regardless of the variables used for reconstruction.

#### Second-order MUSCL reconstruction

For a scalar reconstruction component $$s_i$$, form $$\Delta_-s_i=s_i-s_{i-1}$$ and $$\Delta_+s_i=s_{i+1}-s_i$$. In `ReconsHLLC.h`, `recon_scheme = 2` selects the piecewise-linear MUSCL reconstruction from `recon.H`. The generalised minmod limiter gives the slope and face values:

$$
\sigma_i=\operatorname{minmod}\!\left(
  \theta\,\Delta_-s_i,\,
  \tfrac12(\Delta_-s_i+\Delta_+s_i),\,
  \theta\,\Delta_+s_i
\right),
\qquad
s_L=s_i+\tfrac12\sigma_i,\quad
s_R=s_{i+1}-\tfrac12\sigma_{i+1}.
$$

Minmod returns the common sign times the smallest magnitude when the arguments have the same sign, and zero otherwise. The parameter $$\theta$$ is `plm_theta`, typically between 1 and 2. At a local extremum the limited slope vanishes, recovering the cell value. The separate `riemann_t` solver in `Riemann.h` uses a fixed $$\theta=2$$ and limits characteristic increments formed from neighbouring primitive-state differences in a basis local to the cell.

#### Higher-order WENO and TENO reconstruction

In `reconshllc_t`, `recon_scheme` selects the reconstruction at compile time. Each choice supplies states to the same HLLC flux calculation.

| `recon_scheme` | Face-state reconstruction | Cells per side |
| --- | --- | --- |
| `1` | Piecewise constant | 1 |
| `2` | MUSCL with a limited linear slope | 3 |
| `3` | WENO-Z3 | 3 |
| `4` | WENO-JS5 | 5 |
| `5` | WENO-Z5 | 5 |
| `6` | TENO5 | 5 |

For the five-point options, the left state uses cells $$i-2$$ through $$i+2$$ and the right state uses the reflected stencil, cells $$i-1$$ through $$i+3$$. The [WENO and TENO section](numerical-methods.md#weno-and-teno) gives the candidate polynomials, smoothness indicators and nonlinear weights. Use the face-state coefficients for HLLC.

For smooth pointwise data, the direct difference of even exact pointwise face fluxes has a leading $$\Delta x^2 F'''/24$$ error in the pointwise flux derivative on a uniform grid. The alternative finite-difference formulations in [Un (2025) and Qiao (2026)](numerical-methods.md#references) add flux-derivative corrections before differencing. Cerisse uses the HLLC face flux directly. The fifth-order labels describe the nominal face-state reconstruction.

#### Primitive, conservative and characteristic variables

Cerisse advances the conserved state $$U=(\rho,\rho\boldsymbol u,\rho E,\rho Y_k)$$, where $$E$$ is total energy per unit mass and $$Y_k$$ is the mass fraction of species $$k$$. In a direct conservative reconstruction, each component of $$U$$ would be interpolated and the face velocities, pressure and mass fractions would then be recovered using the thermodynamic closure. Primitive reconstruction interpolates density, velocity, pressure and composition directly. These procedures can yield different face states because the conversion between representations and the reconstruction are generally nonlinear.

`ReconsHLLC.h` provides two choices through `recon_char_var`:

* With `false`, the code reconstructs primitive components directly.
* With `true`, the code forms local characteristic combinations from each stencil cell's primitive state, reconstructs the components and inverts the transformation on each side of the face. The acoustic combinations separate the pressure and normal-velocity contributions. Tangential velocities and species mass fractions are reconstructed directly in both modes.

Let $$u_n$$ denote the face-normal velocity, $$c$$ the sound speed and $$\gamma$$ the value stored in the primitive gamma slot. The characteristic combinations in the code are

$$
\begin{aligned}
\texttt{recon\_sys}=0:\quad
w_0 &= \rho-p/c^2, &
w_\pm &= \tfrac12(p/c\pm\rho u_n), &
w_{\mathrm{th}} &= c,\\
\texttt{recon\_sys}=1:\quad
w_0 &= \rho(1-1/\gamma), &
w_\pm &= \tfrac12(p\pm\sqrt{\gamma\rho p}\,u_n), &
w_{\mathrm{th}} &= \gamma.
\end{aligned}
$$

The first form recovers $$p=c(w_++w_-)$$, $$\rho=w_0+p/c^2$$ and $$u_n=(w_+-w_-)/\rho$$. The second recovers $$p=w_++w_-$$, $$\rho=w_0/(1-1/\gamma)$$ and $$u_n=(w_+-w_-)/\sqrt{\gamma\rho p}$$. This cell-local transformation differs from the common face-based Roe projection used for [split-flux reconstruction](numerical-methods.md#choosing-a-reconstruction-in-cerisse). Direct conservative-component reconstruction has no selector in `reconshllc_t`.

In both modes, the code clips negative reconstructed mass fractions and normalises the composition. It falls back to the adjacent cell states if either reconstructed density or pressure fails the positivity test or the velocity check detects a NaN. It then obtains the face energy from the thermodynamic closure and adds the kinetic energy. The HLLC wave-speed estimates use the adjacent cells' sound speeds.

## Rusanov Scheme

The[ Rusanov](numerical-methods.md#references) flux is a simple upwind flux that requires a single wave-speed estimate. In the current implementation, it is very compact and can be used to perform quick tests. The numerical flux function is typically given by:

$$
F_{i+1/2}= \frac{1}{2} \left( F_{i+1} + F_{i} \right) - \frac{1}{2} \left( \left| \lambda_{i+1} \right| + \left| \lambda_i \right| \right) (U_{i+1} - U_i)
$$

where $$\lambda_i$$ ​ is the local characteristic speed at the i-th cell (often taken as the maximum eigenvalue of the Jacobian of the flux function).

## Central differences

The simplest approach is to create a central interpolation based on values of the fluxes evaluated at cell points

$$
F_{i+1/2}=  \mathcal{L} \left ( .. F_{i-1}, F_{i}, F_{i+1}, F_{i+2} .. \right) = \sum_{k= -H}^{H} F_{i-k} \alpha_{k+H}
$$

where H would be the number of cells in the stencil, which would correspond to the order. For example, for a 4<sup>th</sup> order estimate, _H_ would be 2 and the formulation would be:

$$
F_{i+1/2}= \alpha_0 F_{i-1} +  \alpha_1 F_{i}  +  \alpha_2 F_{i+1}  +  \alpha_3 F_{i+2}
$$

where $$F_i \equiv F(U_i)$$. The interpolation coefficents can be obtained from Taylor series around the cell face $$i+1/2$$, see next sections.

### Coefficents for interpolation and first derivatives (finite differences)

To obtain the coefficients, we evaluate the function using a series expansion around cell face $$i+1/2$$, which will correspond to $$x=0$$

$$
\phi(x) \approx \phi_{i+1/2}   +  x  f' + \frac{x^2}{2!}  f'' 
+ \frac{x^3}{3!} f''' + \frac{x^4}{4!}  f''''
+ \frac{x^5}{5!} f''''' + \mathcal{O}(x^6)
$$

for simplicity $$f' \equiv {d \phi}/{dx}$$,  and all derivatives evaluated at  the cell face $$i+1/2$$. For symmetric interpolation of order 2, we need 1 point at the left and another one at the right (for a total of 2) . For order 4 , 4 points are required, etc. Evaluating the expression at node points: $$x_{i+1}= \Delta x/2$$, $$x_{i+2}= 3 \Delta x/2$$ , etc. For example at $$x_{i-2}= -5 \Delta x/2$$, we get

$$
\phi_{i-2} \approx \phi_{i+1/2}   -  \frac{5 \Delta x}{2}  f' + \frac{(5/2 \Delta x) ^2}{2!}  f'' 
- \frac{(5/2 \Delta x)^3}{3!} f''' + \frac{(5/2 \Delta x)^4}{4!}  f''''
- \frac{(5/2 \Delta x)^5}{5!} f''''' +  \mathcal{O}(\Delta x^6)
$$

Rearranging coefficents and remove truncation error for clarity, we obtain the six neighbouring points

$$
\phi_{i-2} = \phi_{i+1/2}   -  \frac{5}{2} \Delta x f' + \frac{25}{8}  (\Delta x)^2 f'' 
- \frac{125 }{48} (\Delta x)^3 f''' + \frac{625}{384}  (\Delta x)^4f''''
- \frac{3125}{3840} (\Delta x)^5 f'''''
$$

$$
\phi_{i-1} = \phi_{i+1/2}   -  \frac{3}{2} \Delta x f' + \frac{9}{8}  (\Delta x)^2 f'' 
- \frac{27}{48} (\Delta x)^3 f''' + \frac{81}{384}  (\Delta x)^4f''''
- \frac{243}{3840} (\Delta x)^5 f'''''
$$

$$
\phi_{i} = \phi_{i+1/2}   -  \frac{1}{2} \Delta x f' + \frac{1}{8}  (\Delta x)^2 f'' 
- \frac{1}{48} (\Delta x)^3 f''' + \frac{1}{384}  (\Delta x)^4f''''
- \frac{1}{3840} (\Delta x)^5 f'''''
$$

$$
\phi_{i+1} = \phi_{i+1/2}   +  \frac{1}{2} \Delta x f' + \frac{1}{8}  (\Delta x)^2 f'' 
+ \frac{1}{48} (\Delta x)^3 f''' + \frac{1}{384}  (\Delta x)^4f''''
+ \frac{1}{3840} (\Delta x)^5 f'''''
$$

$$
\phi_{i+2} = \phi_{i+1/2}   +  \frac{3}{2} \Delta x f' + \frac{9}{8}  (\Delta x)^2 f'' 
+ \frac{27}{48} (\Delta x)^3 f''' + \frac{81}{384}  (\Delta x)^4f''''
+ \frac{243}{3840} (\Delta x)^5 f'''''
$$

$$
\phi_{i+3} = \phi_{i+1/2}   +  \frac{5}{2} \Delta x f' + \frac{25}{8}  (\Delta x)^2 f'' 
+ \frac{125}{48} (\Delta x)^3 f''' + \frac{625}{384}  (\Delta x)^4f''''
+ \frac{3125}{3840} (\Delta x)^5 f'''''
$$

This can be arranged in a matrix system

$$
A f = \Phi
$$

$$
A = 
\left(
\begin{array}{cccccc}
1 & -5/2 & 25/8 & -125/8 & 625/384 & -3125/3840 \\
1 & -3/2 & 9/8  & -27/48 &  81/384 & -243/3840 \\
1 & -1/2 & 1/8  &  -1/48 &  1/384  &   -1/3840 \\
1 & 1/2  & 1/8  &   1/48 &  1/384  &    1/3840 \\
1 & 3/2  & 9/8  &  27/48 &  81/384 &  243/3840 \\
1 & 5/2  & 25/8 & 125/48 & 625/384 &  3125/3840
\end{array}
\right)
$$

with the  array of unknowns

$$
f=
\left(
\begin{array}{c}
\phi_{i+1/2}        \\
\Delta x f'         \\
(\Delta x)^2 f''    \\
(\Delta x)^3 f'''   \\
(\Delta x)^4 f''''  \\
(\Delta x)^5 f''''' \\
\end{array}
\right)
$$

and the "known" information at nodes

$$
\Phi = 
\left(
\begin{array}{c}
\phi_{i-2}        \\
\phi_{i-1}         \\
\phi_{i}     \\
\phi_{i+1}    \\
\phi_{i+2}   \\
\phi_{i+3}  \\
\end{array}
\right)
$$

We look for a vector of weights $$\underline{\alpha} = (\alpha_0, \alpha_1, ... \alpha_5 )$$such that that $$\underline{\alpha} \cdot \Phi^T = f_{desired}$$ provides desired approximation for interpolation $$\phi_{i+1/2}$$ or gradients at the interface.&#x20;

For example to obtain the first derivative, all terms should cancel except terms involving $$\Delta x f'$$ that should be 1, therefore the desired function should be $$f_{desired} =( 0, 1, 0, 0, 0 )$$

The system to solve wold be:

$$
\underline{\alpha} A^T = f_{desired}
$$

which can be solved directly (check script `solve.py` in `tools/numerics`) and the solution is  the required coefficents expressed as fractions. For example, the fourth and sixth order derivatives evaluated at cell faces are:

$$
\left.{\frac{d\phi}{dx}} \right|_{i+1/2} = \frac{1}{\Delta x } \left( \frac{-1}{24}\phi_{i+2}  + \frac{9}{8} \phi_{i+1} -
 \frac{9}{8} \phi_{i} + \frac{1}{24} \phi_{i-1}\right)  + \mathcal{O}(\Delta x)^4
$$

$$
\left.{\frac{d\phi}{dx}} \right|_{i+1/2} = \frac{1}{\Delta x } \left( 
 \frac{3}{640} \phi_{i+3}   -  \frac{25}{384}\phi_{i+2}  + \frac{75}{64} \phi_{i+1} -
 \frac{75}{64} \phi_{i} .   + \frac{25}{384} \phi_{i-1}  -  \frac{3}{640} \phi_{i-2} \right)    + \mathcal{O}(\Delta x)^6
$$

To obtain symmetrical interpolations, set $$f_{desired} = (1,0,0,0,0,0)$$ and the expressions are

$$
\phi_{i+1/2} =  -  \frac{1}{16}\phi_{i+2}  + \frac{9}{16} \phi_{i+1} +
                   \frac{9}{16} \phi_{i}   - \frac{1}{16} \phi_{i-1}     + \mathcal{O}(\Delta x)^4
$$

$$
\phi_{i+1/2} =  
 \frac{3}{256} \phi_{i+3}   -  \frac{25}{256}\phi_{i+2}  + \frac{75}{128} \phi_{i+1} +
 \frac{75}{128} \phi_{i}    - \frac{25}{256} \phi_{i-1}  +  \frac{3}{256} \phi_{i-2}    + \mathcal{O}(\Delta x)^6
$$

### Coefficents for interpolation and first derivatives (finite volume)

The above coefficients are based on a finite difference, where

$$
\phi_{i+1} = \phi(x_{i+1})
$$

However, **Cerisse** uses the _finite volume_ approach, where the solution obtained

$$
\hat{\phi}_{i}  = \frac{1}{\Delta x} \int_{x_{i-1/2}}^{x_{i+1/2}} \phi(x) dx
$$

In a finite difference, the interpolated value at $$i+1/2$$  is (assuming fourth order)

$$
\phi_{i+1/2}= \alpha_0 \phi_{i-1} +  \alpha_1 \phi_{i}  +  \alpha_2 \phi_{i+1}  +  \alpha_3 \phi_{i+2}
$$

while in a _finite volume_, the interpolated value would be

$$
\phi_{i+1/2}= \hat{\alpha}_0 \hat{\phi}_{i-1} +  \hat{\alpha}_1 \hat{\phi}_{i}  +  \hat{\alpha}_2 \hat{\phi}_{i+1}  +  \hat{\alpha}_3 \hat{\phi}_{i+2}
$$

In   second order  methods, both coefficients $$\alpha_k = \hat{\alpha}_k$$ are the same $$\alpha=\hat{\alpha}$$.  However, this changes for higher order approximations. To build the matrix of coefficients, we re-use the Taylor expansion of the previous section, expanding from the face

$$
\phi(x) \approx \phi_{i+1/2}   +  x  f' + \frac{x^2}{2!}  f'' 
+ \frac{x^3}{3!} f''' + \frac{x^4}{4!}  f''''
+ \frac{x^5}{5!} f''''' + \mathcal{O}(x^6)
$$

Integrating

$$
I = \int \phi(x) dx  = \phi_{i+1/2} x  +  \frac{x^2}{2}  f' + \frac{x^3}{3!}  f'' 
+ \frac{x^4}{4!} f''' + \frac{x^5}{5!}  f''''
+ \frac{x^6}{6!} f'''''
$$

The finite volume representations (in 1D) are just differences of the above, for example  to obtain the value at $$i-2$$:

$$
\hat{\phi}_{i-2} = \frac{1}{\Delta x } \left[ I(x_{i-3/2}) - I(x_{i-5/2}) \right]
=\phi_{i+1/2}   +  \frac{1}{2}\left[ (3/2)^2 - (5/2)^2 \right] \Delta x  f' - \frac{1}{3!} \left[ (3/2)^3 - (5/2)^3 \right]  (\Delta x)^2 f'' \\ 
+ \frac{1}{4!} \left[ (3/2)^4 - (5/2)^4 \right] (\Delta x)^3 f''' - \frac{1}{5!} \left[ (3/2)^5 - (5/2)^5 \right]  (\Delta x)^4  f''''
+ \frac{1}{6!}  \left[ (3/2)^6 - (5/2)^6 \right](\Delta x)^5 f'''''
$$

Rearranging the coefficents we obtain the six neighbouring finite volume points estimated from derivatives and values at the interface.

$$
\hat{\phi}_{i-2} =
\phi_{i+1/2}   - \frac{5}{2}  (\Delta x) f' + \frac{19}{6}  (\Delta x)^2 f'' 
 - \frac{65}{24} (\Delta x)^3 f''' + 
 \frac{211}{120} (\Delta x)^4 f'''' - \frac{665}{720} (\Delta x)^5 f'''''
$$

$$
\hat{\phi}_{i-1} =
\phi_{i+1/2}   - \frac{3}{2}  (\Delta x) f' + \frac{7}{6}  (\Delta x)^2 f''  
- \frac{15}{24} (\Delta x)^3 f''' +  \frac{31}{120} (\Delta x)^4 f''''
- \frac{63}{720} (\Delta x)^5 f'''''
$$

$$
\hat{\phi}_{i} =
\phi_{i+1/2}   -  \frac{1}{2}\Delta x  f' + \frac{1}{6}  (\Delta x)^2 f'' 
- \frac{1}{24} (\Delta x)^3 f''' + \frac{1}{120} (\Delta x)^4  f''''
- \frac{1}{720}  (\Delta x)^5 f'''''
$$

$$
\hat{\phi}_{i+1} =
\phi_{i+1/2}   +  \frac{1}{2}\Delta x  f' + \frac{1}{6}  (\Delta x)^2 f'' 
+ \frac{1}{24} (\Delta x)^3 f''' + \frac{1}{120} (\Delta x)^4  f''''
+ \frac{1}{720}  (\Delta x)^5 f'''''
$$

$$
\hat{\phi}_{i+2} = \phi_{i+1/2}   + \frac{3}{2}  (\Delta x) f' + \frac{7}{6}  (\Delta x)^2 f''  + \frac{15}{24} (\Delta x)^3 f''' + 
 \frac{31}{120} (\Delta x)^4 f'''' + \frac{63}{720} (\Delta x)^5 f'''''
$$

$$
\hat{\phi}_{i+3} = \phi_{i+1/2}   + \frac{5}{2}  (\Delta x) f' + \frac{19}{6}  (\Delta x)^2 f''  + \frac{65}{24} (\Delta x)^3 f''' + 
 \frac{211}{120} (\Delta x)^4 f'''' + \frac{665}{720} (\Delta x)^5 f'''''
$$

Following the same process as with finite difference we obtain the matrix coefficents (note that is very similar to the finite differenced one, but numbers in columns above 3 change)&#x20;

$$
A = 
\left(
\begin{array}{cccccc}
1 & -5/2 & 19/6 &  -65/24 & 211/120 & -665/720 \\
1 & -3/2  & 7/6 &  -15/24 &  31/120 &  -63/720 \\
1 & -1/2  & 1/6  &  -1/24 &   1/120 &   -1/720 \\
1 & 1/2   & 1/6  &   1/24 &   1/120 &    1/720 \\
1 & 3/2   & 7/6 &   15/24 &  31/120 &   63/720 \\
1 & 5/2  & 19/6 &   65/24 & 211/120 &  665/720
\end{array}
\right)
$$

and we obtain the coefficients solving the same system

$$
\underline{\alpha} A^T = f_{desired}
$$

The derivatives in the face are

$$
\left.{\frac{d\phi}{dx}} \right|_{i+1/2} = \frac{1}{\Delta x } \left( \frac{-1}{12}\hat{\phi}_{i+2}  + \frac{5}{4} \hat{\phi}_{i+1} -
 \frac{5}{4} \hat{\phi}_{i} + \frac{1}{12} \hat{\phi}_{i-1}\right)  + \mathcal{O}(\Delta x)^4
$$

$$
\left.{\frac{d\phi}{dx}} \right|_{i+1/2} = \frac{1}{\Delta x } \left( 
 \frac{1}{90} \hat{\phi}_{i+3}   -  \frac{5}{36}\hat{\phi}_{i+2}  + \frac{49}{36} \hat{\phi}_{i+1} -
 \frac{49}{36} \hat{\phi}_{i}    + \frac{5}{36} \hat{\phi}_{i-1}  -  \frac{1}{90} \hat{\phi}_{i-2} \right)    + \mathcal{O}(\Delta x)^6
$$

Interpolation schemes are similarly found by setting $$f_{desired} = (1,0,0,0,0,0)$$ and the result is:

$$
\phi_{i+1/2} =  -  \frac{1}{12}\hat{\phi}_{i+2}  + \frac{7}{12} \hat{\phi}_{i+1} +
                   \frac{7}{12}\hat{\phi}_{i}   - \frac{1}{12} \hat{\phi}_{i-1}     + \mathcal{O}(\Delta x)^4
$$

$$
\phi_{i+1/2} =  
 \frac{1}{60} \hat{\phi}_{i+3}   -  \frac{2}{15} \hat{\phi}_{i+2}  + \frac{37}{60} \hat{\phi}_{i+1} +
 \frac{37}{60} \hat{\phi}_{i}     - \frac{2}{15} \hat{\phi}_{i-1}  + \frac{1}{60} \hat{\phi}_{i-2}    + \mathcal{O}(\Delta x)^6
$$

These formulas are used to evaluate derivatives in the cell faces for viscous terms in the direction normal to the faces (for example in the x-direction).

### Cross-derivatives

In the viscous terms, cross-derivative terms appear, _i.e._ the derivative in the **y** direction has to be compute in the **x** face

$$
\left.{\frac{\partial \phi }{\partial y}} \right|_{i+1/2}
$$

To achieve high order, an interpolation is built from node values. A fourth order interpolation, for example

$$
\left.{\frac{\partial \phi}{\partial y}} \right|_{i+1/2} =
\alpha_0 \left.{\frac{\partial \phi}{\partial y}} \right|_{i-1}
+ \alpha_1 \left.{\frac{\partial \phi}{\partial y}} \right|_{i}
+ \alpha_2  \left.{\frac{\partial \phi}{\partial y}} \right|_{i+2}
+\alpha_3  \left.{\frac{\partial \phi}{\partial y}} \right|_{i+2}
$$

The derivatives are obtained by conventional cell-centred central derivatives at $$i-1$$, $$i$$ , $$i+1$$, etc. For example, using second order, the derivative would be a combination of derivatives of the form:

$$
\left.{\frac{\partial \phi}{\partial y}} \right|_{i-1} = \frac{ \phi_{i-1,j+1} - \phi_{i-1,j-1} }{\Delta y}
$$

### Method of Manufactured Solutions

Using the Method of Manufactured Solutions (MMS), it is possible to calculate the convergence of a numerical method implementation. By introducing a known analytical solution, $$\phi_e$$ and calculating the corresponding source term, the theoretical convergence can be evaluated within both finite difference and finite volume frameworks. If the solution is sufficiently smooth, convergence is observed in the finite volume approach even when a quadrature method is not used for flux integration. This is consistent with [Motheau and Wakefield (2021](numerical-methods.md#references)) observations. The order of convergence remains robust across a wide range of Reynolds numbers, from 0.01 to 100 (see Figures below). As a note, in the finite volume context the analytical solution and the source term, _both_ have to be integrated (as the finite volume solution converges to $$\hat{\phi} \rightarrow \hat{\phi}_e$$ ) :

$$
\hat{S}_\rho = \frac{1}{V} \int S_\rho dV
$$

otherwise the convergence is limited to second order.

<figure><img src="../../.gitbook/assets/ConvergeTheorFD.png" alt=""><figcaption><p>Convergence of <strong>4</strong><sup><strong>th</strong></sup> <strong>central finite difference</strong> approach using MMS solving the 3D Navier-Stokes<br> at three different Reynolds numbers for a perfect gas with <span class="math">\gamma=1.4</span> and Pr=0.7.<br>The relevant python scripts are in <code>tools/numerics</code> </p></figcaption></figure>

<figure><img src="../../.gitbook/assets/Convergence_FV.png" alt=""><figcaption><p>Convergence of <strong>4</strong><sup><strong>th</strong></sup> <strong>central finite volume</strong> approach using MMS solving the 3D Navier-Stokes<br> at three different Reynolds numbers for a perfect gas with <span class="math">\gamma=1.4</span> and Pr=0.7.<br>The relevant python scripts are in <code>tools/numerics</code> </p></figcaption></figure>

{% hint style="warning" %}
The integration of the FV approach is done in symbolic form. This can be extremely costly in full Navier-Stokes with current symbolic python packages,  [Sympy](https://www.sympy.org/en/index.html), despite the simple analytic functions. To  aid this, the density was kept constant to evaluate the MMS in the finite volume case
{% endhint %}

## &#x20;Skew-symmetric

Numerical errors associated with discretisation can be categorised into truncation and aliasing errors ([Kravchenko and Moin, 1997](numerical-methods.md#references); [Lilly, 1965](numerical-methods.md#references)). The concept of numerical order alone is insufficient to fully characterise performance. Key properties such as dissipation, dispersion, and conservation are strongly influenced by the discretisation scheme used for the convective term. To illustrate this, consider a one-dimensional scalar equation and three possible formulations for the nonlinear, hyperbolic term:

$$
\frac{\partial U}{\partial t} + \frac{\partial H U}{\partial x} = 0
$$

$$
H_{div} =\frac{\partial UV }{\partial x}
$$

$$
H_{conv} = U \frac{\partial V }{\partial x} + V \frac{\partial U }{\partial x}
$$

$$
H_{skew} = \frac{1}{2} \left( H_{conv}+ H_{div} \right) = \frac{1}{2} \frac{\partial UV }{\partial x} +\frac{1}{2} \left( U \frac{\partial V }{\partial x} + V \frac{\partial U }{\partial x} \right)
$$

Although the three forms above are equivalent at the continuous level, their discretisations differ significantly in terms of intrinsic properties and performance.

The skew-symmetric form, when used with centred schemes, has been demonstrated to conserve quadratic quantities of interest—such as kinetic energy in the incompressible limit. This conservation is attributed to the reduction of aliasing errors. Furthermore, a Fourier analysis of the three forms reveals that the skew-symmetric formulation possesses superior built-in de-aliasing characteristics [(Blaisdell et al. 1996) ](numerical-methods.md#references).

The method implemented here is the approach of [Ducros et al. (2000)](numerical-methods.md#references) , which capitalises on the built in de-aliasing property of the skew-symmetric operator of centred schemes, while ensuring local conservation by employing the flux-based formulation:

The flux can be derived in a convective an pressure term

$$
F = UV +F_p = F^{adv} + F_p
$$

A second order scheme can be then

$$
F^{adv,skew}_{i+1/2} = \frac{1}{4} \left( U{i} + U_{i+1} \right) \left( V_{i} + V_{i+1} \right)
$$

&#x20;Despite the built-in de-aliasing properties of skew-schemes,  they remain part of the family of centred schemes. As such, they can still face stability challenges. Additional strategies to mitigate oscillations and  handle shock waves are needed.

**Artificial dissipation**

A way to stabilise the mechanism is through two terms following [Jameson et al. (1981)](numerical-methods.md#references)

$$
\frac{\partial F}{\partial x} \approx \left .\frac{\partial F}{\partial x} \right |_{num} + \frac{\partial^2 \alpha_2 U}{\partial x^2} + \frac{\partial^4 \alpha_4 U}{\partial x^4}
$$

The second-derivative term is used to capture discontinuities (hereafter _shock_ term) and the fourth-derivative is to control high-frequency noise (_damping_ term). The shock term acts near discontinuities and the damping in smooth parts of the flow. Using the same conservative form as before, the flux is modified by

$$
F^{adv}_{i+1/2} = F^{skew}_{i+1/2} + \left . \alpha_2 \frac{\partial U}{\partial x} \right |_{i+1/2} +\left . \ \alpha_4 \frac{\partial^3 U}{\partial x^3} \right |_{i+1/2}
$$

The terms can be rewritten using differences, the shock term is

$$
\left . \alpha_2 \frac{\partial U}{\partial x} \right |_{i+1/2} \approx \alpha_2 \frac{\Delta U_{i+1/2} }{\Delta x}
$$

where $$\Delta U_{i+1/2} = U_{i+1}-U_i$$. The flux modification is then (grouping constants)

$$
F^{shock}_{i+1/2} = \epsilon_{i+1/2}^{(2)} \left( U_{i+1} - U_i \right)
$$

The damping term is similarly

$$
\left . \alpha_4 \frac{\partial^3 U}{\partial x^3} \right |_{i+1/2} \approx \frac{\alpha_4}{\Delta x} \left . \frac{\partial^2 \Delta U}{\partial x^2} \right |_{i+1/2}
$$

Using central differences for $${\partial^2 \Delta U}/{\partial x^2}$$ as

$$
\frac{\partial^2 \Delta U}{\partial x^2} = \frac{\Delta U_{i+3/2} - 2 \Delta U_{i+1/2} + \Delta U_{i-1/2} }{\Delta x^2} + \mathcal{O}(\Delta x^2)
$$

and replacing the difference, we get

$$
F^{damp}_{i+1/2} = \epsilon_{i+1/2}^{(4)} \left( U_{i+2} - 3 U_{i+1} + 3 U_i - U_{i-1} \right)
$$

For high-order schemes, the damping term accuracy can be increased by using a high-order central scheme:

$$
\frac{\partial^2 \Delta U}{\partial x^2} = \frac{ -1 /12 \Delta U_{i+5/2} + 4/3 \Delta U_{i+3/2} - 5/2 \Delta U_{i+1/2} + 4/3 \Delta U_{i-1/2} -1/12 \Delta U_{i-3/2} }{\Delta x^2} + \mathcal{O}(\Delta x^4)
$$

the flux is similarly written as

$$
F^{damp}_{i+1/2} = \frac{ \epsilon_{i+1/2}^{(4)} }{12} \left( -U_{i+3} + 17 U_{i+2} - 46 U_{i+1} + 46 U_i - 17 U_{i-1} + U_{i-2} \right)
$$

The parameters $$\epsilon_{i+1/2}^{(2)}$$ and $$\epsilon_{i+1/2}^{(4)}$$ control the second and fourth order dissipation.

$$
\epsilon_{i+1/2}^{(2)}= k^{(2)} | \lambda_{i+1/2} | \psi_{i+1/2}
$$

where $$\psi$$ is the shock/discontinuty detector (with value of 1 close to jumps) and $$\lambda$$ is the eigenvalue. The sensor based on a variable $$\phi$$ is :

$$
\psi_{i} = 2 \frac{|\phi_{i+1} - 2\phi_i + \phi_{i-1} |}{P_{JST} + P_{TVD} + \varepsilon}
$$

where $$\varepsilon$$ is a small offset to ensure the denominator is never zero, while $$P_{TVD} = |\phi_{i+1} -\phi_{i} | + |\phi_{i} -\phi_{i-1} |$$and $$P_{JST} = \phi_{i+1} - 2\phi_i + \phi_{i-1}$$

The original formulation works with a sensor on pressure. **Cerisse** implements the improved approach of [Bouheraoua (2014)](numerical-methods.md#references) by including an additional density sensor and coupling the two as :

$$
\psi = \frac{\psi_\rho^2 + \psi_P^2}{\psi_\rho + \psi_P}
$$

### WENO and TENO

Shock-capturing schemes must resolve discontinuities without introducing large spurious oscillations, while retaining small-scale flow features in smooth regions. **Weighted essentially non-oscillatory** (WENO) schemes blend several candidate reconstructions with smoothness-dependent weights. **Targeted essentially non-oscillatory** (TENO) schemes use a cutoff to discard candidates and combine the survivors with their relative linear weights. When all candidates pass the cutoff, TENO recovers the underlying linear reconstruction exactly. See [Liu et al. (1994), Jiang and Shu (1996), and Fu et al. (2017)](numerical-methods.md#references).

Cerisse uses these reconstructions in two convective-flux paths. In `weno_t`, the input to reconstruction is a characteristic component of a split flux. In `reconshllc_t`, the input is a component of the state, and the reconstructed left and right states are passed to HLLC. The two paths use different candidate polynomials and linear weights. [Un (2025) and Qiao (2026)](numerical-methods.md#references) describe the distinction between flux and state reconstruction. [Patel (2022)](numerical-methods.md#references) discusses the stencil-selection and dissipation trade-offs in hypersonic flow.

#### WENO

For a left-biased reconstruction at $$x_{i+1/2}$$ on a uniform grid, define the three candidate stencils by their index offsets from $$i$$. We number them from left to right, the reverse of the corresponding arrays in the fifth-order routines. Reflect the stencils about the face for the right-biased reconstruction.

| Candidate | Cell offsets | Split-flux candidate in `Weno.h` | Face-state candidate in `recon.H` |
| --- | --- | --- | --- |
| $$p_0$$ | $$(-2,-1,0)$$ | $$(2s_{i-2}-7s_{i-1}+11s_i)/6$$ | $$(3s_{i-2}-10s_{i-1}+15s_i)/8$$ |
| $$p_1$$ | $$(-1,0,1)$$ | $$(-s_{i-1}+5s_i+2s_{i+1})/6$$ | $$(-s_{i-1}+6s_i+3s_{i+1})/8$$ |
| $$p_2$$ | $$(0,1,2)$$ | $$(2s_i+5s_{i+1}-s_{i+2})/6$$ | $$(3s_i+6s_{i+1}-s_{i+2})/8$$ |
| Linear weights $$(d_0,d_1,d_2)$$ | | $$(1,6,3)/10$$ | $$(1,10,5)/16$$ |

Here $$s_j$$ is the scalar input on cell $$j$$. The split-flux polynomials reconstruct an auxiliary numerical flux for a conservative flux difference. The face-state polynomials interpolate to the face. Both use the Jiang–Shu smoothness indicators:

$$
\begin{aligned}
\beta_0 &= \tfrac{13}{12}(s_{i-2}-2s_{i-1}+s_i)^2
           +\tfrac14(s_{i-2}-4s_{i-1}+3s_i)^2,\\
\beta_1 &= \tfrac{13}{12}(s_{i-1}-2s_i+s_{i+1})^2
           +\tfrac14(s_{i-1}-s_{i+1})^2,\\
\beta_2 &= \tfrac{13}{12}(s_i-2s_{i+1}+s_{i+2})^2
           +\tfrac14(3s_i-4s_{i+1}+s_{i+2})^2.
\end{aligned}
$$

The reconstructed value is $$\hat{s}_{i+1/2}=\sum_k\omega_k p_k$$, with $$\omega_k=\alpha_k/\sum_j\alpha_j$$. In WENO-JS5, the unnormalised weight decreases with the candidate's smoothness indicator. WENO-Z5 adds a measure of how the outer indicators differ, $$\tau_Z=|\beta_0-\beta_2|$$:

$$
\alpha_k^{\mathrm{JS}}=\frac{d_k}{(\beta_k+\varepsilon)^2},
\qquad
\alpha_k^{\mathrm{Z}}=d_k\left[1+\left(\frac{\tau_Z}{\beta_k+\varepsilon}\right)^p\right].
$$

For the unmasked split-flux WENO-Z5 reconstruction, `ReconScheme::WenoZ5` uses $$p=1$$ and $$\varepsilon=10^{-40}$$. The HLLC face-state routines use $$\varepsilon=10^{-6}$$ for WENO-JS5 and $$p=2$$, $$\varepsilon=10^{-20}$$ for WENO-Z5. The latter also has a three-point option, labelled WENO-Z3 in `recon.H`. It uses two candidates, the squared first difference on each pair as its indicator, and the absolute difference of those indicators in the Z weights.

#### TENO

The two TENO5 paths use the same candidates and linear weights as their respective WENO-Z5 paths. For an unmasked stencil, both use the following sensor and normalised scores, with $$\varepsilon$$ equal to machine epsilon for the solver's real type:

$$
\tau_T=\left|\,|\beta_0-\beta_2|-
               \frac{\beta_0+4\beta_1+\beta_2}{6}\right|,
\qquad
\xi_k=\frac{\tau_T}{\beta_k+\varepsilon},
\qquad
\gamma_k=(1+\xi_k)^6,
\qquad
\chi_k=\frac{\gamma_k}{\sum_j\gamma_j}.
$$

A candidate with $$\chi_k<C_T$$ receives zero weight. The remaining candidates retain their relative linear weights:

$$
\delta_k=\begin{cases}
0,& \chi_k<C_T,\\
1,& \chi_k\ge C_T,
\end{cases}
\qquad
\omega_k=\frac{d_k\delta_k}{\sum_j d_j\delta_j}.
$$

The split-flux implementation `ReconScheme::Teno5` uses a fixed $$C_T=10^{-4}$$. For HLLC, a positive `teno_cutoff` is used directly. A non-positive value enables the adaptive rule in `recon.H`, evaluated separately for each side and reconstructed component:

$$
\theta=\frac{1}{1+0.1\max_k\xi_k},
\qquad
C_T=10^{-\left(4+\lfloor6\theta\rfloor\right)}.
$$

A larger cutoff rejects more candidates for the same scores. A fixed cutoff must leave at least one candidate active, since the current routine divides by the sum of the retained weights. A value no greater than $$1/3$$ ensures that at least one of the three candidates passes when all three scores are finite. The same guarantee applies to the adaptive cutoff.

#### Choosing a reconstruction in Cerisse

* **Characteristic split-flux reconstruction.** Select `weno_t<ReconScheme::WenoZ5, ProbClosures>` or `weno_t<ReconScheme::Teno5, ProbClosures>` in `prob.h`. The solver uses local Lax–Friedrichs splitting with the maximum characteristic speed $$a$$ over the face stencil. The stored quantities are $$G^\pm=(U\pm F/a)/2$$. It projects them using a common Roe-averaged basis, reconstructs the two branches with opposite upwind biases, transforms them back, and forms $$\widehat{F}=a(\widehat{G}^+-\widehat{G}^-)$$. In immersed- or embedded-boundary builds, the fifth-order routines also mask candidates using the available stencil near the solid. This geometric mask applies independently of the TENO smoothness cutoff.
* **HLLC face-state reconstruction.** Select `reconshllc_t<param_t, ProbClosures>` and set `param_t::recon_scheme` to `3` (WENO-Z3), `4` (WENO-JS5), `5` (WENO-Z5) or `6` (TENO5). The [HLLC extension](numerical-methods.md#high-order-extension) describes primitive and characteristic reconstruction and the fallback to adjacent cell states. Use `teno_cutoff` to select the TENO5 cutoff behaviour described above.

The fifth-order labels refer to the smooth-region reconstruction. The order of the full spatial discretisation also depends on how the numerical flux is formed and differenced. The current implementation uses the HLLC face flux directly. The alternative finite-difference formulations in Un (2025) and Qiao (2026) include an additional flux-derivative correction.

### KEEP

**Kinetic energy and entropy preserving** (KEEP) schemes use central, conservative fluxes for smooth compressible flow. Their design follows the exchanges between kinetic and internal energy in the Euler equations. [Kuya, Totani and Kawai (2018)](numerical-methods.md#references) introduced the second-order Cartesian scheme. [Kuya and Kawai (2020, 2021)](numerical-methods.md#references) extended the approach to non-conforming Cartesian block boundaries and to high-order discretisations on Cartesian and curvilinear grids. The formulation below is the uniform Cartesian case.

#### Kinetic energy, internal energy and entropy

Write $$k=\boldsymbol u\cdot\boldsymbol u/2$$ for specific kinetic energy, $$e$$ for specific internal energy and $$E=e+k$$ for specific total energy. Multiplying the momentum equation by $$u_i$$ and subtracting $$k$$ times the mass equation gives the kinetic-energy balance. Subtracting that balance from the total-energy equation gives the internal-energy balance:

$$
\begin{aligned}
\partial_t(\rho k)+\partial_j(\rho u_j k)+u_j\partial_j p &=0,\\
\partial_t(\rho e)+\partial_j(\rho u_j e)+p\partial_j u_j &=0.
\end{aligned}
$$

The repeated spatial index $$j$$ is summed. The total-energy flux is $$(\rho E+p)u_j$$ because $$\partial_j(pu_j)=u_j\partial_j p+p\partial_j u_j$$. In a periodic domain, the kinetic-energy balance therefore gives $$\mathrm d\int\rho k\,\mathrm dV/\mathrm dt=\int p\,\partial_j u_j\,\mathrm dV$$. Pressure dilatation transfers energy between the kinetic and internal parts. In the inviscid, divergence-free limit the transfer vanishes, and total kinetic energy is preserved.

For a simple compressible fluid of fixed composition, Gibbs' relation is $$T\,\mathrm ds=\mathrm de-p\,\mathrm d\rho/\rho^2$$. Along a smooth inviscid trajectory, continuity gives $$D\rho/Dt=-\rho\,\partial_j u_j$$ and the internal-energy equation gives $$\rho De/Dt=-p\,\partial_j u_j$$. Substitution gives $$Ds/Dt=0$$, or $$\partial_t(\rho s)+\partial_j(\rho u_j s)=0$$. KEEP advances mass, momentum and total energy and builds compatible discrete kinetic- and internal-energy balances from their fluxes.

#### Split terms

A finite-difference operator $$D$$ generally lacks the continuous product rule. Applying $$D$$ to a product and applying it to each factor can therefore give different results. A split form combines analytically equivalent derivative expressions to control these discrete product errors. For example, the quadratic split of $$ab$$ is

$$
\frac12\big[D(ab)+a\,Db+b\,Da\big].
$$

For a three-factor convective flux $$abc$$, the cubic split gives equal weight to $$D(abc)$$, the three terms of the form $$aD(bc)$$ and the three of the form $$abDc$$, with an overall factor of $$1/4$$. On a centred stencil, these splits can be written as differences of symmetric two-point fluxes. The quadratic split gives $$\bar a\bar b$$ and the cubic split gives $$\bar a\bar b\bar c$$, where $$\bar a=(a_L+a_R)/2$$.

#### Second-order KEEP flux

For two adjacent states $$L,R$$ and a Cartesian face with unit normal $$\boldsymbol n$$, write $$u_n=\boldsymbol u\cdot\boldsymbol n$$. The mass, momentum and total-energy fluxes in the original Cartesian formulation are

$$
\begin{aligned}
M &= \bar\rho\,\bar u_n,\\
\widehat{\boldsymbol F}_{\rho\boldsymbol u}
  &= M\bar{\boldsymbol u}+\bar p\,\boldsymbol n,\\
\widehat F_{\rho E}
  &= \underbrace{M\,\frac{\boldsymbol u_L\cdot\boldsymbol u_R}{2}}_{\text{kinetic energy}}
   + \underbrace{M\bar e}_{\text{internal energy}}
   + \underbrace{\frac{p_L u_{n,R}+p_R u_{n,L}}{2}}_{\text{pressure transport}}.
\end{aligned}
$$

The momentum flux uses the same mass flux $$M$$ as continuity. To see the consequence, define $$[a]=a_R-a_L$$. The discrete jump identity $$[k]=\bar{\boldsymbol u}\cdot[\boldsymbol u]$$ gives

$$
[\boldsymbol u]\cdot(M\bar{\boldsymbol u})-[k]M=0.
$$

Thus mass and momentum advection introduce no net kinetic-energy production when summed over internal faces. Locally, contracting the momentum and mass updates with the cell velocity and $$-k$$ gives a kinetic-energy flux $$M\,\boldsymbol u_L\cdot\boldsymbol u_R/2$$. KEEP uses this same flux in the total-energy equation, so it cancels when forming the internal-energy balance.

The pressure term in the energy flux uses cross-products. In one dimension its face difference is exactly $$u_i(Dp)_i+p_i(Du)_i$$ for the centred derivative $$D$$. Subtracting the kinetic-energy pressure work $$u_i(Dp)_i$$ leaves the internal-energy pressure dilatation $$p_i(Du)_i$$. Together, these identities retain the pressure exchange and improve entropy behaviour. The original arithmetic-average KEEP scheme still has a discrete entropy residual because the nonlinear thermodynamic chain rule is only approximated. [Tamaki, Kuya and Kawai (2022)](numerical-methods.md#references) analyse that residual and derive formulations that improve entropy conservation.

#### Higher-order Cartesian fluxes

The higher-order construction in [Kuya and Kawai (2021), §3](numerical-methods.md#references) reuses the same symmetric two-point flux $$\mathcal F(U_L,U_R)$$. For spatial order $$2r$$, the flux at $$i+1/2$$ combines pairs of points that straddle the face, grouped by their separation $$\ell$$:

$$
\widehat F_{i+1/2}
=\sum_{\ell=1}^{r} b_\ell
  \sum_{m=0}^{\ell-1}
  \mathcal F\big(U_{i+1+m-\ell},U_{i+1+m}\big).
$$

Taking the difference of adjacent face fluxes cancels the shared pairs and gives the equivalent centred flux difference $$\sum_{\ell=1}^r b_\ell[\mathcal F(U_i,U_{i+\ell})-\mathcal F(U_{i-\ell},U_i)]/\Delta x$$. The coefficients $$b_\ell$$ are twice the positive-offset coefficients of the corresponding centred first derivative:

| Spatial order | $$b_1$$ | $$b_2$$ | $$b_3$$ |
| --- | --- | --- | --- |
| 2 | $$1$$ | | |
| 4 | $$4/3$$ | $$-1/6$$ | |
| 6 | $$3/2$$ | $$-3/10$$ | $$1/30$$ |

The symmetry and common coefficients carry the two-point kinetic-energy and pressure identities over to the uniform-grid spatial operator. These are semi-discrete properties. Time integration, physical boundary fluxes and coupling across refinement interfaces also affect the balances in a full simulation. The non-conforming-grid extension in Kuya and Kawai (2020) uses dedicated interface treatment.

#### KEEP in Cerisse

The Cartesian kernels in `CentralKEEP.h` and `Keep.h` use the mass, kinetic-energy and pressure fluxes above. The class `keep_t` supports second-, fourth- and sixth-order stencils and uses the thermodynamic closure for internal energy. The multispecies form transports each species with $$M\bar Y_k$$, so the species fluxes sum to $$M$$ when the mass fractions sum to unity. This arithmetic species average does not provide a general entropy-conservative flux for mixtures.

The central KEEP flux is designed for smooth flow. Across shocks, the physical entropy increase must be represented by the discretisation. `keep_t` can add [JST-style dissipation](numerical-methods.md#skew-symmetric) for shock capturing. With dissipation enabled, the non-dissipative kinetic-energy and entropy properties of the central operator no longer apply to the combined flux.

## Time Marching

### Explict Runge-Kutta RK2

A _Runge-Kutta_ 2-stage, 2nd-order method is a time integration scheme that uses two evaluations (stages) of the right-hand side function (RHS) per timestep and achieves second-order accuracy in time.

$$
U^{n+1/2} = U^n + \frac{\Delta t}{2} RHS(U^n)
$$

$$
U^{n+1} = U^n + \Delta t RHS(U^{n+1/2})
$$

### Strong Stability Preserving Runge-Kutta

The _Strong Stability Preserving Runge-Kutta_ with n-stage and m-order, **SSPRK(n,m)**, scheme is a time integration method designed to preserve the strong stability properties (e.g., total variation diminishing, monotonicity) of certain spatial discretisations when applied to hyperbolic PDEs

Some spatial discretisations (like TVD schemes) are non-oscillatory and stable under forward Euler time stepping with a small enough timestep. SSP Runge-Kutta schemes extend this stability to higher-order time integrators by writing the method as a convex combination of forward Euler steps.

$$
\begin{aligned}
U^{(0)} &= U^n, \\
U^{(i)} &= \sum_{j=0}^{i-1} \left( \alpha_{i,j} U^{(j)} + \Delta t \, \beta_{i,j} RHS(U^{(j)}) \right), \quad i = 1, 2, \dots, s, \\
U^{n+1} &= U^{(s)}.
\end{aligned}
$$

To ensure strong stability preservation, the method must satisfy:

* $$\alpha_{i,j} \geq 0$$, $$\beta_{i,j} \geq 0$$
* $$\sum_{j=0}^{i-1} \alpha_{i,j} = 1$$ (convex combination)
* Each stage $$U^{(i)}$$ is a convex combination of forward Euler steps

## Boundary Conditions

### Non-Reflecting Boundary Conditions

Boundary conditions are often the most critical component of high-fidelity simulations of compressible flows. While modern numerical schemes introduce (little) numerical dissipation, they are also unable to damp spurious reflections generated at computational boundaries. Artificial reflections may contaminate the interior solution, generate standing acoustic waves, distort statistics, and even destabilize the simulation. Traditional boundary conditions based on simple extrapolation or fixed primitive variables do not distinguish between information leaving and entering the computational domain. As a consequence, they generally over-specify the problem and generate artificial wave reflections.\
\
Navier-Stokes Characteristic Boundary Conditions (NSCBC), originally introduced by [Poinsot and Lele (1992)](numerical-methods.md#references), overcome this difficulty by exploiting the hyperbolic nature of the compressible Navier-Stokes equations. Instead of prescribing primitive variables directly, the governing equations are decomposed into characteristic waves travelling normal to the boundary. Boundary conditions are then imposed only on waves entering the computational domain, while outgoing waves are computed entirely from the interior solution.&#x20;

#### Physical Interpretation

The compressible Navier-Stokes equations support several families of disturbances:

* pressure (acoustic) waves,
* entropy waves,
* vorticity waves.

Each propagates with a different speed relative to the fluid. Consider a subsonic outlet, the flow velocity is smaller than the local speed of sound,  $$|u| <  c$$&#x20;

Although the fluid leaves the domain, acoustic disturbances are still able to travel upstream. Consequently,  **four** characteristic waves leave the domain, **one** acoustic wave enters the domain and therefore attempting to impose pressure, density and velocity simultaneously produces an over-constrained system that generates reflected waves.<br>

#### Characteristic decomposition

The one-dimensional Euler equations written in primitive variables,

$$
\frac{\partial \bf{Q} }{\partial t}+A \frac{\partial \bf{Q} }{\partial x}=0
$$

where  $$Q= (\rho, \rho u, p)$$ . The Jacobian matrix ,  $$A$$   has three eigenvalues,

$$
\lambda_1=u−c \;\;, \;\;\; \lambda_2=u \;\;, \;\;\;  \lambda_3​=u+c,
$$

which represent the propagation speeds of the characteristic waves.

These correspond to

* left-running acoustic wave,
* entropy/vorticity wave,
* right-running acoustic wave.

The governing equations may therefore be rewritten in characteristic form,

$$
\frac{\partial  W_i}{\partial t}+\lambda_i \frac{\partial W_i }{\partial x}=0
$$

where  $$W_i$$  denote the _characteristic variables_.  The characteristic variables are linear combinations of the primitive flow variables obtained by projecting the Navier–Stokes equations onto the eigenvectors of the Jacobian matrix.  represents one of the physical modes through which information propagates in a compressible flow. In one dimension these correspond to two acoustic waves,  together with convective waves. Although the _characteristic variables_ are mathematical variables rather than directly measurable , they may be interpreted as the amplitudes of the different physical disturbances present in the flow. Along their associated characteristic lines, defined by  $$dx/dt = \lambda_i$$ where these _wave amplitudes_ remain constant in the absence of sources or interactions, which is why they are referred to as **characteristic waves**. The above equation can be rewritten  as:

$$
\frac{\partial  W_i}{\partial t}+\mathcal{L}_i=0
$$

where $$\mathcal{L}_i = \lambda_i {\partial W_i}/{\partial x}$$, these quantities are not waves themselves but the **characteristic rates**.  Physically quantifies how "strong" a particular wave is. In a perfect gas (without reactions)&#x20;

$$
\mathcal{L} = \left[ 
  \begin{array}{cc}
   \lambda_1 \left( \frac{1}{2 \gamma} \frac{\partial \rho}{\partial x} - \frac{\rho}{2 c} \frac{\partial u }{\partial x} +  \frac{\rho}{2 \gamma T} \frac{\partial \rho}{\partial x} \right)     \\
   \\
   \lambda_2 \left( -\frac{\bar{R}T}{ \rho c_p} \frac{\partial \rho}{\partial x} +  \frac{1}{ \gamma } \frac{\partial T}{\partial x} \right)     \\
   \\
   \lambda_3 \left( \frac{1}{2 \gamma} \frac{\partial \rho}{\partial x} + \frac{\rho}{2 c} \frac{\partial u }{\partial x} +  \frac{\rho}{2 \gamma T} \frac{\partial \rho}{\partial x} \right)
  \end{array}
  \right ]
$$

&#x20;Instead of imposing primitive variables, NSCBC prescribes the evolution of the incoming characteristic amplitudes.

The **LODI assumption** is that the flow is locally one-dimensional in the vicinity of the boundary. If we consider a boundary whose outward normal is aligned with the x-direction. LODI assumes that only the normal derivatives determine the characteristic propagation and the equations therefore reduce locally to a one-dimensional characteristic system. This simplification makes it possible to derive explicit expressions for the amplitudes of the incoming and outgoing waves.\
\
**Incoming and outgoing characteristics**

The sign of the characteristic speed determines whether information enters or leaves the computational domain. At a **subsonic outlet** _one_ acoustic characteristic enters, _two_ characteristics leave. Only the incoming waves require boundary conditions and outgoing waves are obtained directly from the numerical solution.\
Rather than prescribing primitive variables directly, the NSCBC method specifies the amplitudes of the **incoming characteristic waves**. The outgoing characteristic amplitudes are computed directly from one-sided spatial derivatives inside the computational domain and therefore carry the physical information generated by the solution itself. The incoming characteristic amplitudes are instead modified according to the desired boundary condition. For example, at a subsonic outlet the incoming acoustic wave is relaxed toward a target pressure, while at a subsonic inlet the incoming waves are relaxed toward prescribed velocity, temperature, or species values.\
Once all characteristic amplitudes are known—both the outgoing waves computed from the interior and the incoming waves imposed through the boundary condition—the complete **LODI system** is assembled. The characteristic equations are then solved to obtain the time derivatives of the primitive variables:

$$
\frac{\partial \rho}{\partial t},  \;\;\;\ \frac{\partial u}{\partial t} \;\;\;\;  \frac{\partial p}{\partial t} \;\;\; ...
$$

These time derivatives are finally converted into the corresponding conservative variables and used by the numerical solver to advance the solution in time.&#x20;

#### References

\[1] Morinishi, Y. (1995). Conservative properties of finite difference schemes for incompressible flow. [Center for Turbulence Research Annual Research Briefs](https://ntrs.nasa.gov/citations/19960022304)

\[2] Blaisdell, G., Spyropoulos, E., and Qin, J. (1996). The effect of the formulation of nonlinear terms on aliasing errors in spectral methods. [Applied Numerical Mathematics, 21(3):207–219](https://doi.org/10.1016/0168-9274\(96\)00005-0)

\[3] Ducros, F., Laporte, F., Soulères, T., Guinot, V., Moinat, P., and Caruelle, B. (2000). High order fluxes for conservative skew-symmetric-like schemes in structured meshes: application to compressible flows. [Journal of Computational Physics, 161(1):114–139](https://doi.org/10.1006/jcph.2000.6492)

\[4] Kravchenko, A. and Moin, P. (1997). On the effect of numerical errors in large eddy simulations of turbulent flows. [Journal of Computational physics, 131(2):310–322](https://doi.org/10.1006/jcph.1996.5597)

\[5] Lilly, D. K. (1965). On the computational stability of numerical solutions of time-dependent non-linear geophysical fluid dynamics problems. [Monthly Weather Review, 93(1):11–25](https://doi.org/10.1175/1520-0493\(1965\)093%3C0011:OTCSON%3E2.3.CO;2)

\[6] Liu, X.-D., Osher, S., and Chan, T. (1994). Weighted essentially non-oscillatory schemes. [Journal of Computational physics, 115(1):200–212](https://doi.org/10.1006/jcph.1994.1187)

\[7] Yuichi Kuya, Soshi Kawai, (2020) A stable and non-dissipative kinetic energy and entropy preserving (KEEP) scheme for non-conforming block boundaries on Cartesian grids, [Computers & Fluids, Volume 200, 104427](https://doi.org/10.1016/j.compfluid.2020.104427)

\[8] Fu, L., Hu, X. Y., and Adams, N. A. (2017). Targeted ENO schemes with tailored resolution property for hyperbolic conservation laws. [Journal of Computational Physics, 349:97–121](https://doi.org/10.1016/j.jcp.2017.07.054)

\[9] Toro, E. F., Spruce, M., and Speares, W. (1994). Restoration of the contact surface in the HLL-Riemann solver. [Shock waves, 4(1):25–34](https://doi.org/10.1007/BF01414629)

\[10] Bouheraoua, L. (2014). Simulation aux grandes échelles et modélisation de la combustion supersonique. [PhD thesis](https://theses.hal.science/tel-01197487v1), Rouen, INSA.

\[11] Shu, C-W. (1988). Total-Variation-Diminishing Time Discretizations. [SIAM Journal of Scientific and Statistical Computing, 9(6):1073-1084](https://epubs.siam.org/doi/abs/10.1137/0909073)

\[12] Rusanov, V. V. E. (1962). The calculation of the interaction of non-stationary shock waves and obstacles. [_USSR Computational Mathematics and Mathematical Physics_, 1(2), 304-320.](https://doi.org/10.1016/0041-5553\(62\)90062-9)

\[13] Motheau E, Wakefield J. (2021). On the numerical accuracy in finite-volume methods to accurately capture turbulence in compressible flows. [_Int J Numer Meth Fluids_, 93, 3020–3033.](https://doi.org/10.1002/fld.5021)

\[14] Jameson, A, Schmidt, W, Turkel, E (1981) Numerical solution of the Euler equations by finite volume methods using Runge Kutta time stepping schemes [_AIAA 1981-1259_ ](https://arc.aiaa.org/doi/abs/10.2514/6.1981-1259)

\[15]  Batten, P,  Clarke, N, Lambert, C and Causon D M (1997) On the Choice of Wavespeeds for the HLLC Riemann Solver.  [_SIAM Journal on Scientific Computing 1997 18:6, 1553-1570_](https://doi.org/10.1137/S1064827593260140)

\[16]  Poinsot, T.J. and Lele, S.K. (1992) Boundary Conditions for Direct Simulations of Compressible Viscous Flows. [_Journal of Computational Physics, 101, 104-129_](https://www.sciencedirect.com/science/article/pii/0021999192900462)<br>

\[17] Jiang, G.-S. and Shu, C.-W. (1996). Efficient implementation of weighted ENO schemes. [Journal of Computational Physics, 126(1):202–228](https://doi.org/10.1006/jcph.1996.0130)

\[18] Un, T.-H. (2025). *Joint-Velocity-Scalar Probability Density Function Method for Modelling High-Speed Turbulent Combustion*. PhD thesis, Imperial College London, §2.3.1.

\[19] Qiao, J. (2026). *Numerical Analysis of Supersonic Retropropulsion: Aerodynamics Characteristics, Scaling, and Flow Dynamics*. PhD thesis, Imperial College London, §§2.3.2 and 2.3.4.

\[20] Patel, M. (2022). *Hypersonic Flows Around Complex Geometries with Adaptive Mesh Refinement and Immersed Boundary Method*. PhD thesis, Imperial College London, §2.2.

\[21] Kuya, Y., Totani, K. and Kawai, S. (2018). Kinetic energy and entropy preserving schemes for compressible flows by split convective forms. [Journal of Computational Physics, 375:823–853](https://doi.org/10.1016/j.jcp.2018.08.058)

\[22] Kuya, Y. and Kawai, S. (2021). High-order accurate kinetic-energy and entropy preserving (KEEP) schemes on curvilinear grids. [Journal of Computational Physics, 442:110482](https://doi.org/10.1016/j.jcp.2021.110482)

\[23] Tamaki, Y., Kuya, Y. and Kawai, S. (2022). Comprehensive analysis of entropy conservation property of non-dissipative schemes for compressible flows: KEEP scheme redefined. [Journal of Computational Physics, 468:111494](https://doi.org/10.1016/j.jcp.2022.111494)
