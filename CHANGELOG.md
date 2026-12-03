# Changelog

All notable changes to Verity will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- New `Sec_FlatArray` object; fully static object that can be easily used with the GSL matrices and vector objects and views. Using this object with GSL matrix/vector views allows for static allocation and cleanup.
- The `Sec_Integration_Order` enum. Allows the user to select the integration order for solver routines.
- Better error handling messages to the parser and Poisson solver routine.
- Added solver pre-checks (ensuring proper mesh dimension and boundary conditions)
- Verity output file writer; the core now has an official output format that it will release results for. The current output version is as broad as it can be, supporting temporal mesh and solution changes, and nodal, elemental, and elemental-nodal field values.

### Fixed
- Fixed some non-performant `free` function calls in the quadrature loop and the Poisson K_ij integrand function.
- Fixed the order selection for the integration order in the Poisson solver and quadrature test files.
- Fixed a bug where the line element coordinate conversion was dones incorrectly. 
- Fixed a bug where the integration order was not being passed to the 1D quadrature routine.
- Fixed a bug where the Dirichlet conditions were applied to *every* node due to the physical group not being checked.


### Changed
- All element kernel functions (shape function gradients, Jacobian and its inverse) all return the `Sec_FlatArray` object instead of a `gsl_matrix` or `gsl_vector`.
- Updated to the full triangular quadrature tables up to order 5
- Extended the Gauss-Legendre rules up to order 5
- Changed the local element assembly functions and the main Poisson solver routine function to be able to take the integration order from the user.
- Remove the initial redundant `Sec_Element` argument from all shape function and shape function derivative/gradient functions
- Updated multiple functions to now take `const` objects and values
- Boundary conditions function signatures changed since boundary conditions now take the new FObj object.
- The Poisson solver now requires the Solution Field object to output solutions instead of the bare vector method.
- Given the Function Object update to version 0.3.0, the boundary condition function were updated. Besides the signatures now being far simplier, the function *copies* the argument function into the boundary condition. This requires the user to free both the original function and the boundary condition struct.


### Removed
- `init_solver()` and `deinit_solver()` functions; unneeded since the Jacobian inverse calculation is done directly. (Plus, the API was being used wrong regardless.)
- Some error messages in the parser were removed since they triggered at the wrong times, causing a valid mesh file to be flagged as invalid.
- `output_verity_file()` since the new, official output functions have been written in.