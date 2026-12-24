# Speciality and special identities of Malcev algebras

**Zeyu Hao and Liangyun Chen**  
Northeast Normal University

[Read the preprint (PDF)](Speciality_and_Special_Identities_of_Malcev_Algebras.pdf) · [LaTeX source](Speciality_and_Special_Identities_of_Malcev_Algebras.tex) · [Verification programs and instructions](Verification/README.md)

## Results

The paper studies two questions about the commutator algebras of alternative algebras. Which polynomial identities do they satisfy? Which Malcev algebras embed into them?

* Over a field of characteristic zero, every free Malcev algebra is special. All polynomial identities of alternative commutators follow from anticommutativity and the Malcev identity.
* Over any field of characteristic different from 2 and 3, every Malcev algebra of nilpotency class at most six is special. The paper gives a seven-generator nonspecial example of dimension 386 and class seven. It is a quotient of a finite-dimensional special algebra, and every proper quotient of the example is special.

Here nilpotency is defined using products with arbitrary association. The example illustrates why satisfying all the commutator identities does not suffice for an embedding.

## Reproducing the finite computations

Download the repository using **Code → Download ZIP**, extract it, and run the following commands from the repository root. They require Python 3.10 or later and a C++17 compiler supporting GCC integer built-ins.

```sh
cd Verification
python3 verify.py --candidate --second-prime
python3 verify_malcev_embedding.py
python3 -B verify_exterior.py
```

The [verification guide](Verification/README.md) explains the input conventions, expected outputs and the role of each computation in the proofs. Appendix A of the paper gives the mathematical details.

## Manuscript status

This is a research preprint. The programs check finite calculations. The general proofs are presented in the manuscript and have not been formally verified. The paper includes a declaration describing the use of OpenAI's ChatGPT in developing the arguments, preparing the programs and drafting the text.
