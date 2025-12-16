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
	abstract = {Applying evolutionary genomics to microbial and viral community sequence information presents significant challenges. Metagenomic sequences are typically stored in large databases of short-read fragments with unknown relationships. Available tools for analysis are often slow, rely on incomplete subsets of data, or focus on narrowly defined sub-problems. Moreover, existing tools often depend on simplistic model assumptions or treat inferences as empirical data, which can distort downstream analyses. In this work, we present theory and initial validation of the first stage of a fast, one-shot Bayesian approach to metagenomic evolutionary analysis. Our primary result here demonstrates effective use of simple models in experimental design using collections of short proximal short oligonucleotide sequences (kmers) to detect probable homologs, and validates the speed, sensitivity and specificity of this approach in a test set of whole Prochlorococcus genome sequences.Significance Statement The Hydroplane algorithm provides an efficient framework for analyzing co-evolutionary relationships among microbial and viral genomes using metagenomic data. Hydroplane guides the identification of homologous regions, estimates lineage diversity, and reveals evolutionary events such as mutation, divergence, selection, and horizontal gene transfer. Its computationally lightweight design supports scalable genome clustering and adaptation analyses, enabling the study of rare microbial and viral genomes across diverse ecological contexts. With an accessible implementation, Hydroplane broadens the scope of evolutionary genomics research, offering critical insights into host-pathogen dynamics and supporting biopreparedness through the study of microbial and viral genetic relationships.Competing Interest StatementThe authors have declared no competing interest.Office of Biological and Environmental Research, 81832Office of Science, DE-AC05-76RL01830Department of Energy, DE-AC05-76RL01830},
	URL = {https://www.biorxiv.org/content/early/2025/10/15/2025.10.14.682387},
	eprint = {https://www.biorxiv.org/content/early/2025/10/15/2025.10.14.682387.full.pdf},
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
