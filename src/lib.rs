//! # lau-complex-agents
//!
//! Complex analysis and holomorphic dynamics for agents —
//! contour integration, residue theory, Riemann surfaces, and Julia sets as agent decision boundaries.

pub mod agent_complex;
pub mod conformal_map;
pub mod contour;
pub mod entire;
pub mod harmonic;
pub mod holomorphic;
pub mod julia;
pub mod potential;
pub mod residue;
pub mod riemann_surface;

pub use agent_complex::{AgentComplex, BoundaryClassification, ReasoningReport};

/// Compiles and runs the examples in the README.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
