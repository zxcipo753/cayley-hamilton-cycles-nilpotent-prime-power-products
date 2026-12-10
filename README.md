# Hamilton cycles in Cayley graphs of products of a p-group and a cyclic q-group

Peiwei Wu and Qian Peng  
Corresponding author — Qian Peng, <qianpeng@student.unimelb.edu.au>  
December 11, 2026

[Read the preprint](paper/main.pdf) · [LaTeX source](paper/main.tex)

## Main results

Let $P$ be a nontrivial finite $p$-group of order $h$ and minimum generator number $r$. Let $q\ne p$ be prime, $q>\max\{h-1,(h/p)^r\}$, and $a\ge1$. For odd $p$, every connected undirected Cayley graph on $P\times C_{q^a}$ has a Hamilton cycle. The same holds for $p=2$ when $\Phi(P)\subseteq Z(P)$. For an arbitrary finite $2$-group, it holds for each symmetric generating set containing $(s,z)$ with $s\notin\Phi(P)$ and $q\nmid z$.

The signed counts of Witte's directed Hamilton words span $\mathbb F_q^r$. When all basis coordinates vanish modulo $q$, two Hamilton paths with a common endpoint allow one layer of a quotient cycle to be changed. An exact-length product argument closes the other layers. The theorem includes every generating set on $(C_3\wr C_3)\times C_{q^a}$ for all primes $q>729$. The wreath factor has class three and noncyclic derived subgroup $C_3^2$.

Proposition 2 constructs a squarefree cyclic kernel, with arbitrarily large prime factors, for which every labelled Hamilton word of a prescribed quotient has nongenerating voltage. In the explicit example on $C_3^2\times C_{955049953}$ the graph upstairs has a Hamilton cycle. Its twelve quotient count vectors explain why repetition from this projection always splits into components.

## Finite certificates

The proofs are in the paper. The standalone Python verifier checks labelled walks, group products, endpoint equality, and maximal minors by exact arithmetic. Every length in the last column follows from a quotient Hamilton word and the order of its voltage.

| Group | Quotient word length | Voltage order | Certified cycle length |
| --- | ---: | ---: | ---: |
| $H_3(\mathbb F_3)\times C_{83^2}$, after switching the first path | 2,241 | 83 | 186,003 |
| $(C_3\wr C_3)\times C_{733^2}$, with a noncentral connector | 59,373 | 733 | 43,520,409 |
| $P_{243}\times C_{251^2}$, using the minors for this basis | 60,993 | 251 | 15,309,243 |
| $P_{243}\times C_{531457^2}$, under the uniform prime bound | 243 | 282,446,542,849 | 68,634,509,912,307 |

The verifier traverses the 186,003-vertex lift explicitly. For the larger cycles it checks every quotient position and computes the order of the return displacement. It also checks the central splice on $(D_4\times D_4)\times C_{25}$, all four torus lifts of lengths 36, 72, 108 and 216 on $H_3(\mathbb F_3)\times Q_8$, the parity character on $Q_8$, and the exhaustive quotient enumeration for the squarefree example. Here $D_4$ has order eight.

Run from this directory with Python 3.12 and its standard library. Both invocations produce identical output ending in **PASS**.

~~~sh
OMP_NUM_THREADS=1 python3.12 -I -B verify.py
OMP_NUM_THREADS=1 python3.12 -O -I -B verify.py
~~~

To check the files as distributed, run the checksum command before rebuilding the manuscript.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tectonic --keep-logs paper/main.tex
~~~

## Citation and licenses

The citation metadata records the author order and correspondence address. [CITATION.cff](CITATION.cff)

The manuscript, LaTeX source, and accompanying text use CC BY 4.0. The Python verifier uses the MIT License. [LICENSE](LICENSE)
