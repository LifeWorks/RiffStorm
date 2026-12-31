//! Reading Hydroplane's `mode` and `control` files.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::config::{Config, Format, Params};
use crate::{Error, Result};

/// Parameters with an effect here; the rest are ignored.
const USED: &[&str] = &[
    "klen",
    "stormsize",
    "boundary",
    "extendtoside",
    "goodmin",
    "filetype",
    "refdir",
    "seqdir",
    "seqprefix",
    "seqext",
    "firstseq",
    "outdir",
    "dofilter",
    "kmerizemode",
    "build_storms",
    "linelimit",
    "minline",
];

#[derive(Debug, Default)]
struct Raw {
    values: HashMap<String, String>,
    fixed: Vec<String>,
}

impl Raw {
    /// `name = value # comment`, or `name = value * comment` to forbid later changes.
    fn read(&mut self, path: &Path) -> Result<()> {
        // The shipped mode file is not valid UTF-8.
        let bytes = std::fs::read(path).map_err(Error::io(path))?;
        for (i, line) in String::from_utf8_lossy(&bytes).lines().enumerate() {
            let (setting, invariant) = match (line.split_once('#'), line.split_once('*')) {
                (Some((s, _)), _) => (s, false),
                (None, Some((s, _))) => (s, true),
                (None, None) => (line, false),
            };
            if setting.trim().is_empty() {
                continue;
            }
            let (name, value) = setting
                .split_once('=')
                .map(|(n, v)| (n.trim(), v.trim()))
                .ok_or_else(|| {
                    Error::parse(path, format!("line {}: expected name = value", i + 1))
                })?;
            if name.is_empty() || value.is_empty() || self.fixed.iter().any(|f| f == name) {
                continue;
            }
            self.values.insert(name.into(), value.into());
            if invariant {
                self.fixed.push(name.into());
            }
        }
        Ok(())
    }

    fn get(&self, name: &str) -> Result<&str> {
        self.values
            .get(name)
            .map(String::as_str)
            .ok_or_else(|| Error::Invalid(format!("missing legacy parameter {name}")))
    }

    fn number<T: std::str::FromStr>(&self, name: &str) -> Result<T> {
        let v = self.get(name)?;
        v.parse()
            .map_err(|_| Error::Invalid(format!("legacy parameter {name}: bad number {v:?}")))
    }

    fn flag(&self, name: &str) -> Result<bool> {
        match self.get(name)? {
            "1" | "t" | "T" | "true" | "TRUE" | "True" => Ok(true),
            "0" | "f" | "F" | "false" | "FALSE" | "False" => Ok(false),
            v => Err(Error::Invalid(format!(
                "legacy parameter {name}: bad boolean {v:?}"
            ))),
        }
    }
}

pub struct Legacy {
    pub config: Config,
    /// Names of parameters that have no effect.
    pub ignored: Vec<String>,
}

/// Loads `mode`, then `control`, which overrides it.
///
/// Paths in the files are taken relative to the control file. The original used the working
/// directory, which is the same place in the documented usage.
pub fn load(control: &Path, mode: &Path) -> Result<Legacy> {
    let mut raw = Raw::default();
    raw.read(mode)?;
    raw.read(control)?;

    for (name, required) in [
        ("kmerizemode", true),
        ("build_storms", true),
        ("dofilter", false),
    ] {
        if raw.flag(name)? != required {
            return Err(Error::Invalid(format!(
                "only {name} = {required} is supported"
            )));
        }
    }
    if raw.number::<i64>("minline")? > 0 {
        return Err(Error::Invalid("only minline = 0 is supported".into()));
    }
    // The shipped limit is 3.5e9 lines; anything a genome could reach would truncate it.
    if raw.number::<i64>("linelimit")? < 1_000_000_000 {
        return Err(Error::Invalid(
            "linelimit below 1000000000 is not supported".into(),
        ));
    }

    let params = Params {
        k: raw.number("klen")?,
        storm_size: raw.number("stormsize")?,
        boundary: raw.number("boundary")?,
        extend_to_side: raw.number("extendtoside")?,
        good_min: raw.number("goodmin")?,
        format: match raw.get("filetype")? {
            "fastq" => Format::Fastq,
            "fasta" => Format::Fasta,
            other => return Err(Error::Invalid(format!("unknown filetype {other:?}"))),
        },
        ..Default::default()
    };
    let base = control.parent().unwrap_or(Path::new(""));
    let mut genomes = vec![];
    if raw.get("firstseq")? != "no" {
        genomes.push(base.join(raw.get("firstseq")?));
    }
    let prefix = format!(
        "{}{}{}",
        raw.get("refdir")?,
        raw.get("seqdir")?,
        raw.get("seqprefix")?
    );
    genomes.extend(find_genomes(base, &prefix, raw.get("seqext")?)?);

    let mut ignored: Vec<String> = raw
        .values
        .keys()
        .filter(|k| !USED.contains(&k.as_str()))
        .cloned()
        .collect();
    ignored.sort();
    Ok(Legacy {
        config: Config {
            genomes,
            out_dir: Some(base.join(raw.get("outdir")?)),
            params,
        },
        ignored,
    })
}

/// Expands `<prefix>*/*.<extension>` in sorted order.
fn find_genomes(base: &Path, prefix: &str, extension: &str) -> Result<Vec<PathBuf>> {
    let (dir, start) = prefix.rsplit_once('/').unwrap_or((".", prefix));
    let suffix = format!(".{extension}");
    let mut files = vec![];
    for sub in list(&base.join(dir), |n| n.starts_with(start))? {
        if sub.is_dir() {
            files.extend(list(&sub, |n| n.ends_with(&suffix))?);
        }
    }
    Ok(files)
}

fn list(dir: &Path, keep: impl Fn(&str) -> bool) -> Result<Vec<PathBuf>> {
    let mut out = vec![];
    for entry in std::fs::read_dir(dir).map_err(Error::io(dir))? {
        let entry = entry.map_err(Error::io(dir))?;
        if keep(&entry.file_name().to_string_lossy()) {
            out.push(entry.path());
        }
    }
    out.sort();
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn invariant_parameters_cannot_be_overridden() {
        let dir = tempfile::tempdir().unwrap();
        let (a, b) = (dir.path().join("a"), dir.path().join("b"));
        std::fs::write(&a, "x = 1 * fixed\ny = 1 # free\n# comment\n").unwrap();
        std::fs::write(&b, "x = 2\ny = 2 # a * b\nempty =\n").unwrap();
        let mut raw = Raw::default();
        raw.read(&a).unwrap();
        raw.read(&b).unwrap();
        assert_eq!(raw.get("x").unwrap(), "1");
        assert_eq!(raw.get("y").unwrap(), "2");
        assert!(raw.get("empty").is_err());
    }

    #[test]
    fn a_line_without_a_value_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a");
        std::fs::write(&path, "\nklen 12\n").unwrap();
        let message = Raw::default().read(&path).unwrap_err().to_string();
        assert!(message.contains("line 2"), "{message}");
    }

    #[test]
    fn reads_the_shipped_files() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("hydroplane");
        let legacy = load(&dir.join("control"), &dir.join("mode")).unwrap();
        assert_eq!(legacy.config.params, Params::default());
        // firstseq is also found by the search.
        assert_eq!(legacy.config.genomes.len(), 3);
        assert!(legacy.ignored.contains(&"plotxdim".to_string()));
    }
}
