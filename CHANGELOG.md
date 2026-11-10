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


### Removed
- `init_solver()` and `deinit_solver()` functions; unneeded since the Jacobian inverse calculation is done directly. (Plus, the API was being used wrong regardless.)
- Some error messages in the parser were removed since they triggered at the wrong times, causing a valid mesh file to be flagged as invalid.