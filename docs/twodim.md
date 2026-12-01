---
icon: square-2
---

# 2-D

## Convection vortex

This test (located in `exm/numerics/covo`) consists of the convection of a two-dimensional vortex in an ideal gas under **Mach = 0.1** using Euler equations. The physical parameters are defined following Onera’s original definition.

The vortex in the centre of the domain is defined by the stream function

$$
\Psi =  \Gamma \exp(-r/R)^2
$$

where _r_ is relative to the initial position of the vortex $$(x_0, y_0 )$$. The velocity is therefore

$$
u = U_0 + \frac{\partial \Psi}{\partial y}   \; \; \; \; \; \; \; \;  v = -\frac{\partial \Psi}{\partial x}
$$

and the pressure

$$
p =  p_0 - \frac{2 \Gamma^2 }{ R^2} \exp(-r/R)^2
$$

The solution is the actual vortex propagated in _x_ and the solution repeats itself every flow-through time $$L/U_0$$ .

The analytical solution can be obtained by differentiating the stream function:

$$
u = U_0  -  \frac{2 \Gamma }{ R^2} \exp(-r/R)^2 (y-y_0)
$$

and

$$
v =   \frac{2 \Gamma }{ R^2} \exp(-r/R)^2 (x-x_0)
$$

The parameters are:

| parameter | value           |
| --------- | --------------- |
| $$p_0$$   | 101300 Pa       |
| $$ho_0$$  | 1.1717047 kg/m3 |
| $$U_0$$   | 35 m/s          |
| $$L$$     | 0.3112 m        |
| $$R$$     | $$L/20$$        |
| $$\beta$$ | 0.04            |

where $$\beta$$ represents the strength of the vortex such that:

$$
\Gamma =  \beta U_0 R \sqrt{ \exp(1)}
$$

<table><thead><tr><th>tested</th><th width="112" align="center">grid</th><th align="right">comment</th></tr></thead><tbody><tr><td>gcc 13.x (Mac)</td><td align="center"><strong>128 x 128</strong></td><td align="right">Euler, CFL=0.5, no-AMR, MPI</td></tr></tbody></table>

To run (with 2 MPI ranks)

```bash
$ mpirun -np 2 ./main2d.gnu.MPI.ex inputs
```

Two prob.h files exist in the folder, the second order MUSCL Riemann solver (`prob.h_riemann`) and the skew-symmetric central difference . Overwrite `prob.h` to run the relevant scheme (before compiling).

### Results

The results and comparison with theory can be seen by

```bash
$ python plot.py
```

All the results are presented after **five** flow through times

<figure><img src=".gitbook/assets/covo.png" alt=""><figcaption><p>Vertical velocity, HLLC Riemann Solver with 2nd order reconstruction</p></figcaption></figure>

The Riemann solver shows strong dissipation. Using the skew-symmetric 4th-order central scheme (without any high-frequency damping), the results exhibit less dissipation and are very close to the exact solution.

<figure><img src=".gitbook/assets/covo_skew.png" alt=""><figcaption><p>Vertical velocity, skew-symmetric 4th order, without damping</p></figcaption></figure>

The distribution of vertical velocity can be seen

<figure><img src=".gitbook/assets/covo_vel.png" alt=""><figcaption><p>Evolution of vertical velocity over five flow through times</p></figcaption></figure>

## Shock Reflection

This test involves a **Mach 10** shock wave incident at 30 degrees (with adiabatic ratio of 1.4). The initial conditions are given in [Berger & Colella (1989)](https://doi.org/10.1016/0021-9991\(89\)90035-1). The top boundary condition varies with time to follow the shock following the unshocked speed. This test uses a tilted domain without EB.

| Tested   |         grid        |                             comment |
| -------- | :-----------------: | ----------------------------------: |
| gcc 11.4 | **56x16**(3 levels) | Euler, MUSCL 200 steps (t=0.2), AMR |

### Boundary Condition Implementation

This test case is an example of how to incorporate complex boundary conditions using the `bcnormal` function. For example, to define manually the south boundary condition in `prob.h`

```cpp
    case  2:  // SOUTH
     if (x[0] < 1. / 6.) {
      // post-shock conditions
      s_ext[URHO] = prob_parm.rho_l;
      s_ext[UMX]  = prob_parm.rho_l * prob_parm.u_l;
      s_ext[UMY]  = prob_parm.rho_l * prob_parm.v_l;
      s_ext[UMZ]  = 0.0;
      s_ext[UET]  =   prob_parm.eint_l + 0.5 *prob_parm.rho_l*
      (prob_parm.u_l * prob_parm.u_l + prob_parm.v_l * prob_parm.v_l);
      }
      else {
      // slip wall
      s_ext[URHO] = s_int[URHO];
      s_ext[UMX]  = s_int[UMX];
      s_ext[UMY]  = -s_int[UMY];
      s_ext[UMZ]  = s_int[UMZ];
      s_ext[UET]  = s_int[UET];
      }
      break;
```

### Results

The density iso-contours and mesh refinement look like:

<figure><img src=".gitbook/assets/shock_reflec.png" alt="" width="563"><figcaption><p>Grid refinement for the Shock reflection case, with density iso-contours in red</p></figcaption></figure>

Comparing 3 and 6 refinement levels. Detail Due to the increased resolution, a Kelvin-Helmholtz rollup can be seen along the principal slip line

<figure><img src=".gitbook/assets/shock3.png" alt=""><figcaption><p>Three refinement levels</p></figcaption></figure>

<figure><img src=".gitbook/assets/shock6.png" alt=""><figcaption><p>Six refinement levels</p></figcaption></figure>

## Heat Diffusion

This test examines AMR behaviour in a temperature diffusion problem with an initial condition defined as:

$$
T =  T_0 + \Delta T  \exp(-r/\delta)^2
$$

with $$T_0 = 300$$ and $$\Delta T = 100$$ , $$\delta$$ somehow determines the "width" of the initial pulse in temperature. The set-up is based on [HAMISH validation case](https://www.ukctrf.com/index.php/benchmarking-of-the-new-software/) using periodic boundary conditions.

| Tested   |         grid        |                 comment |
| -------- | :-----------------: | ----------------------: |
| gcc 14.2 | **64x64**(2 levels) | 200 steps (t=0.02), AMR |

This test case includes only a diffusion term and, as a result, does not conserve mass, momentum, or energy. The initial temperature pulse generates a non-periodic velocity field. This example is designed to assess the performance of the diffusion and heat flux modelling, rather than to represent a real-world scenario. It is important to note that the simulation will fail if heat is allowed to reach the boundaries.

### Results

The initial temperature distribution is

<figure><img src=".gitbook/assets/exm_diff_0.png" alt=""><figcaption><p>Initial condition with a Gaussian hot spot</p></figcaption></figure>

At t=0.02 and with 2 AMR levels, refining on density fluctuations

<figure><img src=".gitbook/assets/exm_diff_AMR.png" alt=""><figcaption></figcaption></figure>

The Temperature distribution at x=0, using `$ python ./plot.py`

<figure><img src=".gitbook/assets/exm_diff_T.png" alt=""><figcaption><p>Temperature evolution after t=0.02</p></figcaption></figure>

## Periodic channel laminar flow

The test is located in `exm/viscwall` and is used to validate the implementation of the viscous terms and follows (approximately) the [HAMISH validation](https://www.ukctrf.com/index.php/benchmarking-of-the-new-software/). A pressure drop is imposed given a volumetric flow rate and Reynolds number

$$
\frac{\partial p}{\partial x} = 12 \frac{Q^2}{L^3 \mbox{Re}}
$$

The implementation is

```cpp
typedef rhs_dt<no_euler_t, viscous_t<methodparm_t, ProbClosures>, user_source_t<ProbClosures> > ProbRHS;
```

The results are compared to the analytical solution for a bulk **Reynolds number of 50**, a volumetric flow rate of 1 cubic metre per second, and a channel width of 1. This example also demonstrates the use of non-dimensional units by relating viscosity to the Reynolds number.

<figure><img src=".gitbook/assets/viscwall.png" alt=""><figcaption><p>Axial velocity calculated with Cerisse compared to analytical expression</p></figcaption></figure>

## Supersonic flow Forward Step

This example examines the behaviour of EBM in a simple canonical case (located in `exm/forward_step`). The test consists of a supersonic flow in a channel at **Mach 3**, encountering a step of height **0.2 h**, where h is the channel height. The flow configuration is the same as that used by [Woodward and Colella (1984)](https://www.sciencedirect.com/science/article/abs/pii/0021999184901426) and the main parameters are summarised below (using non-dimensional units)

| parameter | value |
| --------- | ----- |
| $$p_0$$   | 1     |
| $$ho_0$$  | 1.4   |
| $$U_0$$   | 3     |

where a perfect gas with $$\gamma=1.4$$ is used. The simulation runs until time equals 4. The case is simulated with Skew, Rusanov and WENO schemes at different meshes. A constant time step is used, based on an initial Courant Number (CFL) of 0.32. See Figures 2-3 with density iso-contours (30 contours, linearly spaced between 0.46 and 6.8). A quick png image of the final result can be extracted using python and yt can be extracted by using (see Figure 1)

```sh
$ python ./plot.py
```

<figure><img src=".gitbook/assets/forwardstep.png" alt=""><figcaption><p>Figure 1: Composite image of four methods on the 240 x 80 mesh using the <strong>plot.py</strong> script. Results shown at t=4</p></figcaption></figure>

<figure><img src=".gitbook/assets/stepfig1.png" alt=""><figcaption><p>Figure 2: Three different meshes using Skew-symmetric 4th order methods with dissipation. Results shown at t=4.</p></figcaption></figure>

<figure><img src=".gitbook/assets/stepfig2.png" alt=""><figcaption><p>Figure 3: Three different methods with a mesh 480 x 160. Skew 4th order, Rusanov first order and the HLLC Riemann Solver with second order reconstruction</p></figcaption></figure>

## Hypersonic flow over a cylinder

This setup consists of a perfect gas flowing over a cylinder at Mach 6. The high-speed nature of the flow makes it a strong test case for [Embedded Boundaries](code/ebm.md) and [Flux Redistribution](https://amrex-codes.github.io/amrex/docs_html/EB.html#small-cell-problem-and-redistribution) algorithms.

As mesh refinement increases, cells that are partially covered by the solid boundary contain progressively less fluid volume, leading to a tighter CFL constraint. When using the HLLC/MUSCL Riemann solver _without_ any flux redistribution, the maximum stable CFL number decreases significantly:

* **0.1** for one level of refinement
* **0.05** for two levels
* **0.025** for three levels

However, with flux redistribution enabled, the CFL number can be maintained as high as **0.4**, even with multiple levels of refinement.

The main parameters are summarised below

| parameter | value   |
| --------- | ------- |
| $$p_0$$   | 5000 Pa |
| $$T_0$$   | 223 K   |
| Mach      | 6       |

where a perfect gas with $$\gamma=1.4$$ and molecular weight of 28.96 kg/kmol, is used. The cylinder is 0.5 m in diameter. The simulation runs until time equals **3 ms** . The case is run fixing the CFL number and the total number of steps is around 640 with largest CFL.

<figure><img src=".gitbook/assets/cylinderAMR.png" alt=""><figcaption><p>Figure 4: Density distribution around a cylinder in Mach 6 flow, shown with overlaid computational mesh. Base mesh 80 x 160 with 3 levels of refinement next to cylinder and density gradients</p></figcaption></figure>

This test is highly sensitive to the flux redistribution algorithm (see [available options](input.md) in the input file). With two levels of mesh refinement, cells with fluid fractions as low as approximately 0.006 can appear, _i.e_ less than 1% of the cell volume contains fluid.

This implies that, without any form of redistribution, the CFL number may need to be reduced to below **0.006** to maintain stability. The exact threshold is strongly dependent on the numerical scheme being used. High-order schemes—such as TENO—are particularly susceptible to instabilities in the presence of very small fluid volumes.

<figure><img src=".gitbook/assets/cylindernumerics.png" alt=""><figcaption><p>Figure 5: Snapshot using different numerical methods. The base mesh is 80 × 160, with two levels of refinement applied near the cylinder and in regions of strong density gradients</p></figcaption></figure>

## Von Kármán vortex behind a square cylinder

The set-up (located in `exm/ebm/cylinder_visc`) where a flow of **Mach=0.5** and **Reynolds=100**. The wall is maintained isothermal with a wall temperature approximately 5.2 times the free stream.\
The mesh consists of a 400 x 200 mesh, with two levels of refinement close to the body.\
Skew-symmetric 4th order, using dissipation, with constants **C2=0.5** and **C4=0.016**.

<figure><img src=".gitbook/assets/VonKarmann0000.png" alt=""><figcaption><p>Figure 6: Vorticity plots, showing the von Kármán sheet after the square cylinder. <br>Dimensions scaled with the half width of the square </p></figcaption></figure>

Density contour plots can be seen by (Figure 6 obtained with Visit)

```bash
$ python plot.py
```

## Planar Flame

The set-up (located in `exm/planar_flame`) corresponds to a freely propagating two-dimensional hydrogen-air premixed flame at an equivalence ratio of **0.5**.

The unburned-gas parameters are (1 atm at 298 K):

| parameter  | value     |
| ---------- | --------- |
| $$p_0$$    | 101300 Pa |
| $$T_u$$    | 298 K     |
| $$u_{in}$$ | 0.686 m/s |
| $$l_f$$    | 0.423 mm  |

The domain is approximately 200 x 200 flame thickness (85 x 85 mm). At these conditions the laminar burning velocity is 0.49 m/s.

The flame is initialised with **1D flame profiles** obtained from [Cantera](https://cantera.org/)  using [PMF](chemistry.md#premixed-flame-initialisation)\
by the addition of the following lines in `prob.h`

```cpp
    GpuArray<Real, NUM_SPECIES + 4 > pmf_vals = {0.0}; 

    pele::physics::PMF::PmfData::DataContainer *pmf_data = util->pmfData.getDeviceData();
    pele::physics::PMF::pmf(pmf_data,y1,y2,pmf_vals);

    // PMF--> T,u and Y (P is assumed constant)
    Tt  = pmf_vals[0];
    vxt = pmf_vals[1];
    Real sumrhoY = 0.0;
    for (int n = 0; n < NUM_SPECIES; ++n) {
        Yt[n]   = pmf_vals[3+n];    
    }
```

The `void prob_initdata` function has an additional argument `Utility* util = nullptr` that passes the Utility and the line in `GNUmakefile`:

```
USE_UTILITIES = TRUE
```

This allows the use of the utilities class (see [SET-UP](prob.md#utility)). In the input file the following options have been set

```
# Utilities
cns.use_utility = 1
# Premixed flame initialisation 
util.use_PMF = 1
pmf.datafile = pmf.dat
pmf.do_cellAverage = 1
pmf.v = 1
```

The last entries specify the required utility (**PMF**) and options (file name, average, etc).\
It follows [PelePhysics Utility](https://pelephysics.readthedocs.io/en/latest/Utility.html)

{% hint style="danger" %}
Plots to add, soon ...
{% endhint %}

## Cylinders under supersonic flow

The `exm/ibm/ibm_tests/multi_body` case simulates **seven cylinders** in a **Mach 4 perfect gas** at **Re = 10,000**, with **isothermal walls maintained at 300 K**.

This example demonstrates the [Immersed Boundary Method](theory/ibmeb.md#immersed-boundaries) (IBM) implementation using the **BVH geometry infrastructure**, allowing complex multi-body simulations without requiring CGAL.

The simulation uses a **1024 × 1024 base mesh**, **one AMR refinement level**, and the **WENO5** high-order scheme. Cylinder geometries are defined through simple `x,y` coordinate files (`circle1.dat`, `circle2.dat`, ...). \
Per-body surface outputs for **heat flux** and **wall shear stress** are stored in:

```
surf/circle1/, surf/circle2/, ...
```

<figure><img src=".gitbook/assets/multi_Tavort.png" alt=""><figcaption><p>Figure 7: Composite temperature and vorticity magnitude (obtained with Visit) </p></figcaption></figure>

All these options are defined in the input file

```
#-------------------------------- IMMERSED BOUNDARY ---------------------------#
ib.filename = circle1.dat circle2.dat circle3.dat circle4.dat circle5.dat circle6.dat circle7.dat
ib.move = 0
ib.plot_surf = 1
ib.surf_file = ./surf/surf
ib.surf_int  = 50
```
