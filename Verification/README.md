# Speciality and special identities of Malcev algebras

Supplementary verification programs for the paper by Zeyu Hao and Liangyun Chen.

## Running the checks

Use Python 3.10 or later and a C++17 compiler with GCC integer built-ins. The programs need no additional Python packages, downloaded data or precomputed matrices. Keep the files in one directory. Run the following from that directory, with compiler assertions enabled.

```sh
python3 verify.py --candidate --second-prime
python3 verify_malcev_embedding.py
python3 -B verify_exterior.py
```

The first command uses g++ by default. To select a different compiler, set the CXX environment variable to the executable path. The executables are compiled and run in a temporary directory. The signed degree-ten calculations can take several minutes. The two Python-only calculations are independent of the first command.

## What the programs verify

* **verify.py** checks the Pieri-rule coverage of all 94 partitions in degrees 8, 9 and 10, then computes the 11 signed character averages by integer arithmetic. It builds and runs the C++ programs and compares their numerical output with the corresponding expected files. Use --combinatorics-only to run the character and partition checks alone. Omitting --candidate skips the test of the 2017 expression. Omitting --second-prime skips the repeat computations modulo 113.
* **verify_small.cpp** computes upper bounds for the ordinary multilinear components through degree seven and ranks of the three- and seven-dimensional evaluations. The prime is 251. See Appendix A.1.
* **verify_profiles.cpp** calculates the upper bounds, tensor ranks and joint ranks for the eleven signed profiles modulo 127. A negative block denotes alternation. A positive block denotes symmetrization. See Appendix A.2.
* **verify_candidate.cpp** tests the additional profile (-4,2,2,2) over the field with 251 elements. It reduces the superized polynomial from the 2017 conference abstract directly, with the four alternating variables represented by a single odd letter. It also computes the two evaluation ranks on this profile. This is a separate check of the printed formula. The characteristic-zero conclusion for this expression follows from the representation-theoretic argument in the paper.
* **verify_malcev_embedding.py** verifies the six polarizations, all 18,900 Sagle rows up to cyclic rotation, 2,100 rows from the four defining relations, and the seven terms in the evaluation of the quasi-identity. It computes all 127 rational context ranks, certifies that the ranks are unchanged in every characteristic other than 2 and 3, and checks the exact determinants used in the proof through degree six. The selected determinants are taken in the original integer matrices. Modular elimination is used only to select the rows and columns. See Sections 8–10 and Appendix A.4.
* **verify_exterior.py** uses the ordinary products defining the alternative algebras in Section 5 to evaluate commutators directly. It checks the normalized coordinates against the chain rules on 945 words of degree six and 10,395 words of degree seven. It also checks the expression of Theta as a linear combination of the two evaluations. Arithmetic is in the ring of Eisenstein integers, represented by pairs of integers. The program imports verify_malcev_embedding.py.

## Interpreting the checks

The expected text files contain the numerical outputs of the respective programs. The C++ rank computations use fixed seeds. The samples supply actual rows giving lower bounds. The upper bounds come from relations. A rank found modulo a prime bounds the rational rank of the integer matrix from below, and the corresponding quotient dimension from above. The prime 113 is a cross-check for the ordinary and signed rank tables. No lifting of a basis from a finite field is required.

In the counterexample calculation the signed term values sum to -144. The seven dimensions are 7, 19, 87, 208, 57, 7, 1. The product of the 127 gcds of the selected maximal minors is 2^643 times 3^320. The determinant checks through degree six give units over every field of characteristic other than 2 and 3.

These programs verify the finite calculations. The arguments for arbitrary degrees, the description of the ideal of relations, and the implications for embeddings are proved in the manuscript. OpenAI's ChatGPT assisted with the mathematical development and the preparation and execution of the programs.

