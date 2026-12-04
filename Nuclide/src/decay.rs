//! Decay modes. Each struct represents a decay mode.

pub(crate) mod decayimpl;
pub(crate) mod dhelper;
pub(crate) mod internal;
pub(crate) mod types;

pub use decayimpl::DecayMode;
pub use types::*;

pub(crate) use dhelper::is_mode_recorded;
