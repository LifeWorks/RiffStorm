//! Run parameters and the TOML configuration file.

use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::{kmer::MAX_K, significance::Background, Error, Result};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Format {
    Fasta,
    Fastq,
}

/// Parameters that determine the hits. Defaults are those shipped with Hydroplane.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Params {
    /// k-mer length.
    pub k: usize,
    /// Number of clouds in a storm.
    pub storm_size: usize,
    /// A match joins a hit when it is closer than this to the hit's location (nt).
    pub boundary: i64,
    /// Only clouds this close to the seed cloud may start a hit.
    pub extend_to_side: i64,
    /// Minimum number of matches in a reported hit.
    pub good_min: usize,
    pub format: Format,
    /// Random sequence model for E-values. Not used in compat mode.
    pub background: Background,
    /// Skip k-mers that occur more often than this in the target, counting both strands.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_occurrences: Option<usize>,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            k: 12,
            storm_size: 100,
            boundary: 6000,
            extend_to_side: 10,
            good_min: 5,
            format: Format::Fasta,
            background: Background::default(),
            max_occurrences: None,
        }
    }
}

impl Params {
    pub fn validate(&self) -> Result<()> {
        if !(1..=MAX_K).contains(&self.k) {
            return Err(Error::Invalid(format!(
                "k must be between 1 and {MAX_K}, got {}",
                self.k
            )));
        }
        if self.storm_size == 0 {
            return Err(Error::Invalid("storm_size must be at least 1".into()));
        }
        Ok(())
    }

    /// Also rejects settings with which the default mode could never report a hit.
    pub fn validate_default(&self) -> Result<()> {
        self.validate()?;
        if self.boundary < 1 {
            return Err(Error::Invalid("boundary must be at least 1".into()));
        }
        if self.extend_to_side < 0 {
            return Err(Error::Invalid("extend_to_side must not be negative".into()));
        }
        if !(1..=self.storm_size).contains(&self.good_min) {
            return Err(Error::Invalid(format!(
                "good_min must be between 1 and storm_size ({}), got {}",
                self.storm_size, self.good_min
            )));
        }
        Ok(())
    }
}

/// Contents of a TOML configuration file. Relative paths are relative to that file.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Config {
    pub genomes: Vec<PathBuf>,
    pub out_dir: Option<PathBuf>,
    pub params: Params,
}

impl Config {
    pub fn load(path: &Path) -> Result<Config> {
        let text = std::fs::read_to_string(path).map_err(Error::io(path))?;
        let mut config: Config = toml::from_str(&text).map_err(|e| Error::parse(path, e))?;
        let base = path.parent().unwrap_or(Path::new(""));
        for p in config.genomes.iter_mut().chain(config.out_dir.as_mut()) {
            *p = base.join(&*p);
        }
        Ok(config)
    }
}
