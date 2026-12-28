# Counting well-aligned pairs of permutations and translation classes of Bruhat intervals

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10456](https://hexagonmath.org/2612.10456).

H. Spink and V. Tewari studied certain pairs of permutations that come up in geometry [1]. They counted them in
two ways for small sizes, and both times the numbers seemed to follow a known pattern. The paper in this
repository, [paper.tex](paper.tex), proves that both patterns go on forever.

## The first count: well-aligned pairs

A permutation is an order of the numbers 1 to n. Take two of them, v and w. The pair is aligned if the 1 of w does
not stand to the left of the 1 of v, and if the numbers of v increase from the place of its own 1 up to the place
where w has its 1. Now delete the 1 from both and repeat the test with the number 2, and so on. A pair that passes
every test is called well-aligned. For n = 3 there are 17 such pairs:

| v | 123 | 132 | 213 | 231 | 312 | 321 |
| --- | --- | --- | --- | --- | --- | --- |
| number of w | 6 | 2 | 4 | 2 | 2 | 1 |

For n = 1, 2, 3, ... the numbers are 1, 3, 17, 147, 1729, 25827, 468593. The conjecture says that their exponential
generating function W satisfies the equation W' = W^2 / (2 - W). In other words, starting with a(0) = 1 one gets every
number from those before it:

    a(m+1) = sum over i = 0, ..., m of binomial(m, i) a(i) a(m-i)
           + sum over i = 0, ..., m-1 of binomial(m, i) a(i+1) a(m-i)

## The second count: classes of intervals

The permutations of n numbers have a partial order, the Bruhat order: a permutation becomes larger when two numbers
that stand in the right order change places. The interval [v,w] is the set of all permutations between v and w. Spink
and Tewari look at the intervals whose lower end v has no three numbers a, c, b, in this order from left to right, with
a < b < c. There are 1 * 3 * 5 * ... * (2n-1) such intervals.

Two of them belong to the same class if one turns into the other when the numbers are renamed, and if this respects the
order. The number of classes is 1, 2, 8, 52, 464, 5184, ... The conjecture says that this is the number of circular planar
electrical networks: flat circuits of resistors in a disk with n contacts on its rim. Two circuits count as the same if,
with suitable values of the resistors, no measurement at the contacts can tell them apart.

The paper proves this, and it gives a recipe that turns every class into a circuit and back. The number of steps from v up
to w in the partial order is the number of resistors in the smallest circuit of its kind.

## The idea of the proofs

The first count: build v by inserting the numbers n, n-1, ..., 1 one after the other. Every new number begins a new
increasing run or cuts a run into two, and the number of possible w is multiplied by a factor that depends only on this
run. This gives a system of differential equations with an exact solution.

The second count: draw every interval as n arcs over a line with 2n points. Number the arcs by their right ends, and
write down which arcs cross. This list is the same for all intervals of a class. It also determines the class. There is a
simple move on the pictures that does not change the class and leads to a picture of a special form, and such a picture
can be found again from its list of crossings. The circuits can be drawn as the same kind of pictures, and both kinds are
put together from the same pieces in almost the same way.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes less than half a minute. The last line has to be
CONFIRMED. The program knows only the definitions. It counts the well-aligned pairs up to n = 7, and it finds all classes of
intervals up to n = 6. It compares the numbers of classes with a given length with a published table for electrical networks
[2]. For n = 3 it prints the numbers in the table above and the eight classes, which are Figure 2 of the paper.

    python3 second_check.py

This takes about ten seconds. It shares no code with the first program and tests the steps of the proofs. For
example, it brings 3000 random pictures with 7 to 24 arcs into the special form and finds them again from their lists of
crossings. Both programs run on GitHub
after every change.

The programs only cover small cases. That the statements hold for every n rests on the proofs, which do not use them.

## Earlier work

- Spink and Tewari [1] introduced the well-aligned pairs and made both conjectures. They also proved that every interval of
  a well-aligned pair is in the class of an interval with a lower end of the special kind.
- J. Alman, C. Lian and B. Tran [2] counted the electrical networks and described them by pictures with arcs, building on work of
  Y. Colin de Verdière, I. Gitler and D. Vertigan and of E. B. Curtis, D. Ingerman and J. A. Morrow.
- The dictionary between intervals and pictures with arcs is due to M. Josuat-Vergès and J. S. Kim [3]. P. Hersh and R. Kenyon [4]
  used it for electrical networks.
- P. D. Hanna recorded the two sequences of numbers and formulas for them in the OEIS [5].

How the work was made is stated in the Acknowledgments of the paper.

1. H. Spink and V. Tewari, [Richardson tableaux and Schubert positivity](https://arxiv.org/abs/2510.12391v2), preprint,
   version 2, 29 July 2026.
2. J. Alman, C. Lian and B. Tran, [Circular planar electrical networks I: the electrical poset
   EP_n](https://arxiv.org/abs/1309.2697v1), preprint, 2013. Journal version: *Journal of Combinatorial Theory, Series A* 132
   (2015), 58-101.
3. M. Josuat-Vergès and J. S. Kim, [Generalized Dyck tilings](https://arxiv.org/abs/1410.1270), *European Journal of
   Combinatorics* 51 (2016), 458-474.
4. P. Hersh and R. Kenyon, [Shellability of face posets of electrical networks and the CW poset
   property](https://arxiv.org/abs/1803.06217), *Advances in Applied Mathematics* 127 (2021), 102178.
5. The On-Line Encyclopedia of Integer Sequences, [A234289](https://oeis.org/A234289) and [A111088](https://oeis.org/A111088).

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
