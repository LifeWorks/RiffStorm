//! Alignment-free homology detection with k-mer storms.
//!
//! A Rust rewrite of Hydroplane (Johnson & Pollock, doi:10.1101/2025.10.14.682387).
//! A *cloud* is a set of k-mers (its seed, and variants if clouds are expanded), a *storm* is a run of adjacent
//! non-overlapping clouds from a reference, and a *tempest* is all storms of a reference.

pub mod chain;
pub mod config;
pub mod divergence;
pub mod error;
pub mod expand;
pub mod extend;
pub mod io;
pub mod kappa;
pub mod kmer;
pub mod legacy;
pub mod matching;
pub mod performance;
pub mod pipeline;
pub mod plot;
pub mod reads;
pub mod report;
pub mod significance;
pub mod stats;
pub mod storm;

pub use error::{Error, Result};
