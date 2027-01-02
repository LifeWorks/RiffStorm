# RiffStorm

RiffStorm finds homologous regions of microbial genomes without alignment and estimates how diverged they are. It
also estimates which fraction of the reads of a metagenome comes from given genomes.

It is a Rust rewrite of [Hydroplane](https://github.com/NWBRaVE/Hydroplane), described in a [preprint](https://doi.org/10.1101/2025.10.14.682387)
by Connah Johnson and David Pollock. Exact
matches of short k-mers ("clouds") that lie close together ("storms") show homology. RiffStorm can reproduce the results of
the original (`--compat`). By default it corrects known defects and adds:

- both strands, exact positions, E-values, and [corrected divergence](docs/STATISTICS.md) with intervals;
- [collinear blocks](docs/BLOCKS.md), which show inversions and translocations;
- [fractions of reads](docs/READS.md) for samples with any number of reads;
- optional [variants of k-mers](docs/CLOUDS.md) from related genomes;
- gzipped input and parallel runs.

## Install

With [Rust](https://rustup.rs) (tested with 1.100 on Linux and on macOS with an Intel processor):

    git clone https://github.com/LifeWorks/RiffStorm.git
    cd RiffStorm
    cargo build --release --locked

The program is `target/release/riffstorm`. `riffstorm COMMAND --help` lists all options.

## Compare genomes

The repository has two *Prochlorococcus* genomes, NATL2A and MIT 0912:

    target/release/riffstorm run --out-dir output --plots references/*/GCA_*/*.fna

This compares every genome with every other one and with itself, in about a second. It writes:

| File | Contents |
|---|---|
| `REF__TARGET.blocks.tsv` | Collinear blocks: positions in both genomes, strand, divergence, E-value. **Start here** |
| `REF__TARGET.hits.tsv` | One row for each place where a storm of the reference matches |
| `summary.json` | Parameters and statistics of every comparison |
| `performance.json` | Time and memory |
| `*.svg` | With `--plots` |

Positions count from 0. Divergence (kappa) is the fraction of changed sites: `kappa_ud` if changes are spread evenly,
`kappa_cud` at third codon positions if only these change. In `summary.json`, use the values under `corrected`, which allow for regions
that are missing or too diverged to find.

`--ref NAME` uses only one genome as the reference. Options can also come from a file, with `--config run.toml`:

    genomes = ["genome1.fna", "genome2.fna.gz"]  # relative to this file
    out_dir = "output"

    [params]
    k = 12
    good_min = 5

For genomes much larger than a few million bases, use a larger k. The program warns if k is too small.

## Reads of a sample

    target/release/riffstorm reads --out-dir output --reads sample_1.fastq.gz --mates sample_2.fastq.gz \
        genome1.fna genome2.fna

`reads.json` has the estimated fraction of the reads for each genome, with an interval. Please note:

- Use `fraction` only if `reliable` is true. Otherwise `detected` is a lower bound. If nearly all reads may be missed, there is no
  `fraction`, only `detected` and an upper limit, `at_most`.
- All relatives of a genome count, not only its own species. Give the genomes of known relatives as references too.
- Give only one of several nearly identical genomes.

See [READS.md](docs/READS.md) for the method and its limits.

## How good is it?

Measured with simulated and real *Prochlorococcus* genomes, and partly with five other groups of bacteria; details are in [VALIDATION.md](docs/VALIDATION.md) and
[PERFORMANCE.md](docs/PERFORMANCE.md).

- **Random hits** are at most 2 times as many as the E-value says for E-values of 0.01 to 10. In other bacteria, which have
  more repeats, storms of 20 k-mers give up to 3 times as many at 0.01 with k = 12, and up to 11 times with k = 13.
- **Divergence**: for a kappa of 0.02 to 0.2, the bias was at most 0.005 in 67 of 80 conditions. The 95% intervals cover the truth in
  only 86% of the runs, and less often in other bacteria.
- **Fractions of reads**: up to a kappa of 0.1, the median is within 2% of the truth if the background is unrelated. At 0.15
  the median is up to 15% off. Above that they cannot be used.
- **Speed**: 12 million pairs of reads against one genome take 34 seconds with 16 threads and 134 MB.

Known limits are tracked as [issues](docs/ISSUES.md): time grows faster than genome length for a fixed k
([#6](https://github.com/LifeWorks/RiffStorm/issues/6)), and intervals of read fractions are too narrow near the limit of detection
([#9](https://github.com/LifeWorks/RiffStorm/issues/9)).

## Coming from Hydroplane

    target/release/riffstorm run --compat --legacy-control hydroplane/control --out-dir output

`--compat` reproduces the original's hits and statistics, including its known bugs. `--legacy-control` reads the original's settings,
and also works without `--compat`. All differences are listed in [DIFFERENCES.md](docs/DIFFERENCES.md). The original Go code is kept
unchanged in `hydroplane/`, `seqmer_hydro/` and `globals_hydro/`.

## Development

    cargo test --release

compares with saved output of the original, among others. The scripts in `bench/` repeat the validation; they need Python
with numpy, and some need genomes or programs that are not in this repository. Changes are listed in
[CHANGELOG.md](CHANGELOG.md).

## Citation and license

Please cite the Hydroplane preprint [below](#citation). RiffStorm is under the same Simplified BSD license as the original; see
[LICENSE](LICENSE) and [DISCLAIMER](DISCLAIMER).

## The original: Hydroplane

Hydroplane is a software platform designed to analyze evolutionary relationships among microbial and viral genomes using metagenomics data. The framework clusters homologous (matching) kmers to identify genome-wide homologous regions and model evolutionary divergence. By assessing the spatial proximity of kmers, Hydroplane detects both identical and divergent sequences, providing detailed insights into genome clusters at multiple hierarchial levels. Hydroplane achieves efficient genome-wide analysis with O(L) complexity, where L is the total length of sequence reads, enabling scalability on standard desktop systems. The implementation in the Go programming language ensures ease of use, minimal reliance on external libraries, and cross-platform compatibility across MacOS, Unix, and Windows. 

### Citation

@article {Johnson2025.10.14.682387,
	author = {Johnson, Connah G. M. and Pollock, David D.},
	title = {Hydroplane I: one-shot probabilistic evolutionary analysis for scalable organizational identification},
	elocation-id = {2025.10.14.682387},
	year = {2025},
	doi = {10.1101/2025.10.14.682387},
	publisher = {Cold Spring Harbor Laboratory},
	journal = {bioRxiv}
}


### License

Hydroplane is made freely available under the terms of Simplified BSD license.
Copyright 2025 Battelle Memorial Institute
Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

This material was prepared as an account of work sponsored by an agency of the United States Government.  Neither the United States Government nor the United States Department of Energy, nor Battelle, nor any of their employees, nor any jurisdiction or organization that has cooperated in the development of these materials, makes any warranty, express or implied, or assumes any legal liability or responsibility for the accuracy, completeness, or usefulness or any information, apparatus, product, software, or process disclosed, or represents that its use would not infringe privately owned rights.
Reference herein to any specific commercial product, process, or service by trade name, trademark, manufacturer, or otherwise does not necessarily constitute or imply its endorsement, recommendation, or favoring by the United States Government or any agency thereof, or Battelle Memorial Institute. The views and opinions of authors expressed herein do not necessarily state or reflect those of the United States Government or any agency thereof.

<div align="center">

PACIFIC NORTHWEST NATIONAL LABORATORY  
operated by  
BATTELLE  
for the  
UNITED STATES DEPARTMENT OF ENERGY  
under Contract DE-AC05-76RL01830  

</div>


### Acknowledgments

This work was supported by the NW-BRaVE for Biopreparedness project funded by the U. S. Department of Energy (DOE), Office of Science, Office of Biological and Environmental Research, under FWP 81832. A portion of this research was performed on a project award (Enhancing biopreparedness through a model system to understand the molecular mechanisms that lead to pathogenesis and disease transmission) from the Environmental Molecular Sciences Laboratory, a DOE Office of Science User Facility sponsored by the Biological and Environmental Research program under Contract No. DE-AC05-76RL01830. Pacific Northwest National Laboratory is a multi-program national laboratory operated by Battelle for the DOE under Contract DE-AC05-76RL01830. A portion of this paper was supported by the University of Colorado School of Medicine.
