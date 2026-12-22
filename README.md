# A Quantum Longest Common Substring Implementation
This repository contains the official code from the paper
> Riccardo Cantone, Giuseppe Falci, Simone Faro, Luigi Giannelli, Arianna Pavone, Damiano Trovato, and Caterina Viola. 2026. Quantum LCS in Practice: Circuits, Optimizations, and Evaluation. In Proceedings of the 35th International Symposium on High-Performance Parallel and Distributed Computing (HPDC '26). Association for Computing Machinery, New York, NY, USA, 691–698. https://doi.org/10.1145/3806645.3816161
>
> Abstract:
> 
> We present a full-scale implementation and experimental evaluation of a quantum algorithm for the Longest Common Substring (LCS) problem in the circuit model, bridging the gap between recent theoretical advances and practical realization. Building upon a previously proposed $\tilde{O}(\sqrt{n})$ depth quantum circuit, we develop a modular implementation in Qiskit that supports non-binary alphabets and incorporates several key enhancements, including a deterministic BBHT-inspired Grover search, domain expansion via ancillary qubits to stabilize amplitude amplification, and circuit-level optimizations that reduce overhead. Our approach is validated through an extensive experimental campaign over a binary alphabet augmented with two termination symbols and length 16 demonstrating an overall accuracy of 98.4%. The results show that errors are both rare and small, with a consistent conservative bias toward underestimation, and that the algorithm maintains high performance across a wide range of input configurations. We further analyze the behavior of the algorithm under realistic noise models, showing a progressive degradation of accuracy and identifying a structural asymmetry in the error patterns induced by the oracle. These findings provide concrete evidence that circuit-based quantum algorithms for string processing can achieve reliable behavior in ideal settings, while highlighting key challenges for their deployment on noisy quantum devices.

which is about an implementation of the Quantum Longest Common Substring algorithm, from the paper

> *Domenico Cantone, Simone Faro, Arianna Pavone, Caterina Viola,
  Quantum algorithms for longest common and palindromic substrings in the circuit model*.
>
> Abstract:
> 
> The Longest Common Substring (LCS) and Longest Palindromic Substring (LPS) problems are fundamental challenges in string processing,
  traditionally solved in linear time using classical computation through suffix trees. Recent breakthroughs by Le Gall and Seddighin
  [1] introduced sublinear quantum query algorithms, while Akmal and Jin [2] further improved the LCS complexity to $\tilde{\mathcal{O}}(n2/3)$.
  While these results are remarkable in the quantum query model, their practical implementation on real quantum hardware remains elusive.
  In this paper, we bridge this gap by presenting the first $\tilde{\mathcal{O}}(n)$ quantum algorithms for both LCS and LPS in the circuit model of computation.
  Our circuits are explicitly constructed and analyzed in terms of size and depth, achieving polylogarithmic overheads while preserving the $\tilde{\mathcal{O}}(n)$ depth bound.
  This provides, for the first time, concrete circuit-level blueprints and resource estimates for quantum solutions to LCS and LPS.
  Keywords: Quantum computing; Text processing; Sequence analysis

The code in this project provides an accurate implementation of the classical-quantum hybrid algorithm of the paper, 
while also applying some optimizations and some strategies (like a BBHT-inspired approach to the Grover search and 
2 auxillary qubits to optimize the search on large solution spaces).

## Folder structure

```
quantum-longest-common-substring/
├── .gitignore
├── LICENSE
├── README.md                      you are here! :)
├── data/
│   ├── 16char-2bit.csv            benchmarks on 16 chars strings - 2 bit encoding
│   ├── 8char-2bit.csv             benchmarks on 8 chars strings - 2 bit encoding
│   └── analysis.ipynb             
├── playground/
│   └── dna.ipynb                  quantum-LCS in a bioinformatics <3 inspired scenario
└── src/
    ├── QLCS.py                    the actual code!
    ├── QuantumLCS.ipynb
    └── for-testing.ipynb
```

## To cite this work

```
@conference{20.500.11769_715911,
    author = {Cantone, Riccardo and Falci, Giuseppe and Faro, Simone and Giannelli, Luigi and Pavone, Arianna and Trovato, Damiano and Viola, Caterina},
    title = {Quantum LCS in Practice: Circuits, Optimizations, and Evaluation},
    year = {2026},
    publisher = {ACM},
    address = {New York},
    booktitle = {Proceedings of the 35th International Symposium on High-Performance Parallel and Distributed Computing (HPDC 2026), July 13–16, 2026, Cleveland, OH, USA},
    url = {https://doi.org/10.1145/3806645.3816161},
    doi = {10.1145/3806645.3816161}
}
```
