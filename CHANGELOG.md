# Changelog

All notable changes to Verity will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- New `Sec_FlatArray` object; fully static object that can be easily used with the GSL matrices and vector objects and views. Using this object with GSL matrix/vector views allows for static allocation and cleanup.

### Fixed
- Fixed some non-performant `free` function calls in the quadrature loop and the Poisson K_ij integrand function.


### Changed
- All element kernel functions (shape function gradients, Jacobian and its inverse) all return the `Sec_FlatArray` object instead of a `gsl_matrix` or `gsl_vector`.