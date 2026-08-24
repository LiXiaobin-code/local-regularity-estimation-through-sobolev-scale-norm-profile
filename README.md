# Local Regularity Estimation through Sobolev Scale Norm Profile

This repository contains the MATLAB codes used for the numerical experiments in the paper *Local Regularity Estimation through Sobolev Scale Norm Profile*.

The repository includes the basic one-dimensional tests and the application examples used in the paper. Each script or example folder can be run separately.

If you use this code, please cite the paper.

## One-dimensional tests

- [`local_matern_interpolation1.m`](./local_matern_interpolation1.m): local Matérn interpolation near smooth and nonsmooth points.
- [`eta_growth_matern_native_norm2.m`](./eta_growth_matern_native_norm2.m): growth of the native norm with respect to the Sobolev order.
- [`matern_local_regularity_estimation3.m`](./matern_local_regularity_estimation3.m): local regularity estimation for a piecewise function.
- [`bandlimited_sobolev_step_interpolation4.m`](./bandlimited_sobolev_step_interpolation4.m): interpolation of a step function with band-limited Sobolev kernels.
- [`nearest_convex_hull_covering6.m`](./nearest_convex_hull_covering6.m): construction of a local stencil whose convex hull contains the evaluation point.
- [`triangle_vertex_edge_cover7.m`](./triangle_vertex_edge_cover7.m): vertex and edge cases in stencil selection.
- [`matern_rkhs_critical_m8.m`](./matern_rkhs_critical_m8.m): native norm growth near the critical Sobolev order.
- [`matern_eta_n_dependence9.m`](./matern_eta_n_dependence9.m): dependence of the norm profile on the number of data points.
- [`matern_epsilon_effect10.m`](./matern_epsilon_effect10.m): effect of the Matérn shape parameter.
- [`secant_curvature_compare10.m`](./secant_curvature_compare10.m): comparison of the secant and curvature estimators.

These scripts can be run directly from the repository root. The two regularity estimators are implemented in [`estimate_regularity_secant.m`](./function/estimate_regularity_secant.m) and [`estimate_regularity_curvature.m`](./function/estimate_regularity_curvature.m).

## Regularity mapping and regularity-aware differentiation

- [`2D synthetic function`](./Regularity%20Mapping%20and%20Regularity-Limited%20Differentiation%20on%20a%202D%20Synthetic%20Function): regularity mapping, stencil shifting, and regularity-aware RBF-FD differentiation. Run [`main.m`](./Regularity%20Mapping%20and%20Regularity-Limited%20Differentiation%20on%20a%202D%20Synthetic%20Function/main.m).
- [`Turbulent data`](./Regularity%20Mapping%20and%20Differentiation%20in%20Turbulent): regularity mapping and regularity-aware differentiation on turbulent-flow data. Run [`main.m`](./Regularity%20Mapping%20and%20Differentiation%20in%20Turbulent/main.m).

The data and cached results needed for these two examples are included in their folders.

## Three-dimensional conservation laws

- [`3D Burgers equations`](./3D_Burgers%20equations): AP-cp-WENO solution and regularity detection on a surface. Run [`APcpWENO_3D_fast.m`](./3D_Burgers%20equations/APcpWENO_3D_fast.m). The plotting scripts are [`A_test.m`](./3D_Burgers%20equations/A_test.m), [`B_test.m`](./3D_Burgers%20equations/B_test.m), and [`C_test.m`](./3D_Burgers%20equations/C_test.m).
- [`3D shallow-water equations`](./3D_Shallow-water%20equations): AP-cp-WENO solution and regularity detection for the reduced shallow-water system. Run [`APcpWENO_3D_fast_SWE.m`](./3D_Shallow-water%20equations/APcpWENO_3D_fast_SWE.m). The plotting scripts are [`test.m`](./3D_Shallow-water%20equations/test.m) and [`plot_result_SWE_v2.m`](./3D_Shallow-water%20equations/plot_result_SWE_v2.m).

## Requirements

The codes require MATLAB. Some scripts also use the Statistics and Machine Learning Toolbox, Parallel Computing Toolbox, and Multiprecision Computing Toolbox. Precompiled MEX files are included for the large three-dimensional tests.

Run each application example from its own folder. Some folders contain precomputed `.mat` files and generated figures, so the reported results can be inspected without repeating the most expensive calculations.
