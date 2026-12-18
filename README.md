# Five-party perfect tensors at dyadic replica indices

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions (50% each): supervision and computational resources.

[Ten-page note](proof.pdf) · [Source](proof.md) · [Research record](log.md) · [Selected redacted tool excerpts](trace.jsonl)

For the five-party multi-entropy contraction of a normalized state with every two-party marginal maximally mixed, is

$$
 |Z_n|\le d^{-(2n^4-2n^2+\mathbf1_{\{n\equiv 2\bmod 3\}})}
$$

at every positive power of two $n\ge2$? Here $d$ is the common local dimension, $n$ is the Rényi index, and the contraction uses $n^4$ copies and their conjugates. This problem arises from our work on which five-party data can be invisible after **every** merger of two parties.

The note provides the following results for review. Exponents here are in bounds of the form $|Z_n|\le d^{-E}$; larger means stronger.

| Index | Exponent certified for all AME states | Exponent realized in dimension four |
|---:|---:|---:|
| 2 | 25 | 25 |
| 4 | 480 | 480 |
| 8 | 8,004 | 8,065 |
| $2^h,\ h\ge4$ | $2n^4-6n^2+16n-15$ | $2n^4-2n^2+\mathbf1_{\{n\equiv2\bmod3\}}$ |

There is also a separate result at index four: two qubit stabilizer states, each with three qubits at each of five parties, are equivalent by local basis changes after any pair merger but have five-party multi-entropies differing by 5/96 bits. See Sections 6–8. This answers the motivating qubit reduction question negatively in this setting; it does not determine the general extremal bound above.

## Reproduce

Use Python 3.10 or later, tested with 3.12.3. Only the standard library and the two order files are required.

~~~sh
python3 -B orders.py
python3 -B audit.py
python3 -B rank.py
python3 -B graded.py
~~~

- [Order checker](orders.py), [index four](order4.txt), [index eight](order8.txt), [output](orders.out). The checker validates every entry and counts edges. A search heuristic is unnecessary for verification.
- [Independent edge scan, projection and grouping checks](audit.py), [output](audit.out). Includes 15 negative controls. All 51 nontrivial partitions of each of the two states are checked in two representations.
- [Direct binary rank](rank.py), [output](rank.out). The field examples use power bases. At index eight the first example has 16,384 binary input bits.
- [Graded computation](graded.py), [output](graded.out). Sparse elimination in truncated polynomial coordinates; 50 comparisons with both direct translation ranks and the commutator formula.

## Verify an improved order

~~~sh
python3 -B orders.py 8 order8.txt 16008
~~~

Replace the arguments by the index, a whitespace-separated list of all integers from 0 through $2n^4-1$ in the proposed order, and the minimum score. The score equals **twice** the certified exponent. See Section 5 for site indexing. Use 16130 to test for the full conjectured bound at index eight. Rejection says only that this particular ordering is invalid or insufficient. An order at one index is not a general proof.

## Build the PDF

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
~~~

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, verification and writing. Our text and data: CC BY 4.0. Our code: Apache-2.0. Short third-party source excerpts are attributed in the log and proof.
