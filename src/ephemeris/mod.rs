//! Ephemeris data and the engine that answers "where is this body?".
//!
//! [`Engine`](crate::Engine) reads NASA/NAIF SPK kernels (`spk`) or the
//! compact `.aeph` format (`aeph`), evaluates their Chebyshev series
//! (`cheb`), and returns [`State`](crate::State)s of a [`Body`](crate::Body).

pub mod aeph;
pub(crate) mod apparent;
pub(crate) mod body;
pub(crate) mod centers;
pub mod cheb;
pub(crate) mod engine;
pub(crate) mod spk;
pub(crate) mod state;
