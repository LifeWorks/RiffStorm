# RiffStorm

A Rust rewrite of [Hydroplane](https://github.com/NWBRaVE/Hydroplane), in progress. The original Go
code is kept in this repository, and its README follows below.

    cargo build --release
    target/release/riffstorm run --out-dir output genome1.fna genome2.fna
    target/release/riffstorm plot-hits output/genome1__genome2.hits.tsv hits.svg
    target/release/riffstorm plot-heatmap output/summary.json heatmap.svg

This writes one table of hits per pair of genomes, `summary.json`, and time and memory per stage in
`performance.json`. Input may be gzipped. With `--ref NAME`, only that genome is the reference;
`--threads N` limits the threads (default: all cores), and `--plots` draws everything during the run.

`--compat` reproduces the original's hits and statistics, including its known bugs; the default mode
corrects them. `--legacy-control hydroplane/control` reads the original's settings in either mode.
See [differences](docs/DIFFERENCES.md), [known defects](docs/ISSUES.md) and
[performance](docs/PERFORMANCE.md).
How E-values and divergence are computed is in [statistics](docs/STATISTICS.md),
and how collinear blocks are found in [blocks](docs/BLOCKS.md).
Clouds can be [expanded](docs/CLOUDS.md) with variants from related genomes.
`riffstorm reads` estimates [which fraction of the reads](docs/READS.md) of a sample comes from given genomes.

# Hydroplane

Hydroplane is a software platform designed to analyze evolutionary relationships among microbial and viral genomes using metagenomics data. The framework clusters homologous (matching) kmers to identify genome-wide homologous regions and model evolutionary divergence. By assessing the spatial proximity of kmers, Hydroplane detects both identical and divergent sequences, providing detailed insights into genome clusters at multiple hierarchial levels. Hydroplane achieves efficient genome-wide analysis with O(L) complexity, where L is the total length of sequence reads, enabling scalability on standard desktop systems. The implementation in the Go programming language ensures ease of use, minimal reliance on external libraries, and cross-platform compatibility across MacOS, Unix, and Windows. 

## Citation

@article {Johnson2025.10.14.682387,
	author = {Johnson, Connah G. M. and Pollock, David D.},
	title = {Hydroplane I: one-shot probabilistic evolutionary analysis for scalable organizational identification},
	elocation-id = {2025.10.14.682387},
	year = {2025},
	doi = {10.1101/2025.10.14.682387},
	publisher = {Cold Spring Harbor Laboratory},
	journal = {bioRxiv}
}


## License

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


## Acknowledgments

This work was supported by the NW-BRaVE for Biopreparedness project funded by the U. S. Department of Energy (DOE), Office of Science, Office of Biological and Environmental Research, under FWP 81832. A portion of this research was performed on a project award (Enhancing biopreparedness through a model system to understand the molecular mechanisms that lead to pathogenesis and disease transmission) from the Environmental Molecular Sciences Laboratory, a DOE Office of Science User Facility sponsored by the Biological and Environmental Research program under Contract No. DE-AC05-76RL01830. Pacific Northwest National Laboratory is a multi-program national laboratory operated by Battelle for the DOE under Contract DE-AC05-76RL01830. A portion of this paper was supported by the University of Colorado School of Medicine.
