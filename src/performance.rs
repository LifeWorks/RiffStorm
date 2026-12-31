//! Time and memory used by each stage of a run.

use std::time::Instant;

use serde::Serialize;

#[derive(Debug, Serialize)]
pub struct Stage {
    pub name: &'static str,
    /// Wall-clock time.
    pub seconds: f64,
    /// Highest resident memory of the process up to the end of this stage. Only on Linux.
    pub peak_memory_bytes: Option<u64>,
}

#[derive(Debug, Serialize)]
pub struct Performance {
    pub threads: usize,
    pub comparisons: usize,
    pub stages: Vec<Stage>,
}

impl Performance {
    pub fn time<T>(&mut self, name: &'static str, work: impl FnOnce() -> T) -> T {
        let start = Instant::now();
        let out = work();
        self.stages.push(Stage {
            name,
            seconds: start.elapsed().as_secs_f64(),
            peak_memory_bytes: peak_memory(),
        });
        out
    }
}

impl std::fmt::Display for Performance {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(
            f,
            "{} comparisons, {} threads",
            self.comparisons, self.threads
        )?;
        for s in &self.stages {
            write!(f, "; {} {:.2} s", s.name, s.seconds)?;
        }
        if let Some(bytes) = self.stages.last().and_then(|s| s.peak_memory_bytes) {
            write!(f, "; peak memory {} MB", bytes / 1_000_000)?;
        }
        Ok(())
    }
}

fn peak_memory() -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find_map(|l| l.strip_prefix("VmHWM:"))?;
    let kib: u64 = line.trim().strip_suffix(" kB")?.parse().ok()?;
    Some(kib * 1024)
}
