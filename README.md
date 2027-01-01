# Ranks in the Plackett-Luce model and exponential spacings

By Dylan Ireland, December 2026, revised January 2027. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10711](https://hexagonmath.org/2612.10711).

Several machines are started at the same time, and each of them runs until it breaks down. The machines do not age: a machine
that still runs is as good as new. Some machines are better than others. We write down the gaps: the time until the first
breakdown, the time from the first to the second breakdown, and so on.

If a gap is long, then the machines that are still running are probably good ones, and one expects that the later gaps are
long, too. In 2000 B.-E. Khaledi and S. Kochar conjectured [1] that any two gaps have a covariance that is not negative, for
all numbers of machines and all failure rates. They proved it for three machines. The note in this repository,
[paper.tex](paper.tex), proves it for four machines, and for some pairs of gaps for every number of machines.

Update, January 1, 2027: the conjecture is now proved for every number of machines. Y. Huang published a proof [3] on December 31,
2026, a few days after this repository. It uses another method, and it contains result 4 below. A second work of Huang [4] gives a
proof of the statement that was left open in result 3, and it contains the results 1, 2 and 3. For failure rates with only two
different values, T. Hu, F. Wang and Z. Zhu had proved a stronger property of the gaps in 2006 [5].

## A small example

One good machine breaks down once per day on average, and two bad machines break down twice per day on average. The rates are
1, 2, 2. The next machine to break down is each one with a probability proportional to its rate.

- The good machine is the first one with probability 1/5. Then two bad machines are left, and the next two gaps are 1/4 and
  1/2 of a day on average.
- Otherwise the good one and a bad one are left, and the next two gaps are 1/3 and 5/6 of a day on average.

So both gaps are larger in the second case, and their covariance is 1/5 * 4/5 * (1/3 - 1/4) * (5/6 - 1/2) = 1/225.

The good machine is the first, second or third one with the probabilities 1/5 = 3/15, 4/15 and 8/15.

## The results

1. The main theorem is about the position of one machine in the order of the breakdowns, for any number of machines. If a
   machine is at least as likely to be the last one as to be the last but one, then every position is at least as likely for it
   as the position before.
2. If a machine is less likely to be the second one than to be the first one, then it is still less likely to be the third one.
3. So for at most four machines the probabilities of the positions of a machine never rise after they have fallen. If this is
   known for every number of machines, then the whole conjecture follows. This note does not prove it for five or more machines;
   see [4] for a later proof.
4. The conjecture is true for four machines. For n machines it is true for the gaps 2 and j, for the gaps 3 and n, and for the
   gaps n-1 and n. For five machines only the gaps 3 and 4 are missing here; see [3] for all pairs.

The order of the breakdowns is a well-known model for rankings, the Plackett-Luce model: one draws the items one after another
without replacement, always with probabilities proportional to their weights.

## The idea of the proof

Call the machine in question the clock, because it rings when it breaks down. For the last two positions there is an exact
formula: it compares the clock with a mixture of clocks that have the rates of the other machines. For the other positions the
same mixture gives an inequality, and this inequality has the right direction because the function 1/x is convex. What is left is
a comparison of a few one-dimensional distributions. The step from the positions to the gaps goes over the first machine that
breaks down.

## Check it

    python3 verify.py
    python3 second_check.py

They need Python 3.8 or later and no other packages, and each one takes a few seconds. The last line has to be CONFIRMED.
Both programs calculate with exact fractions. The first program knows only the definitions. It lists all orders of the breakdowns
for up to six machines and checks the results for 499 choices of the rates, and also for machines for which the last two
positions are almost equally likely. The second program shares no code with the first one. It tests the formulas and
inequalities in the proofs. That the results hold for all rates rests on the
proofs.

How the work was made is stated in the Acknowledgments of the note.

## References

1. B.-E. Khaledi and S. Kochar, [Dependence among spacings](https://doi.org/10.1017/S0269964800144055), Probability in the
   Engineering and Informational Sciences 14 (2000), 461-472. Pages 466 and 472.
2. R. L. Plackett, [The analysis of permutations](https://doi.org/10.2307/2346567), Applied Statistics 24 (1975), 193-202.
3. Y. Huang (GitHub user alvinhhh), [Dependence between the gaps in an exponential
   race](https://github.com/alvinhhh/solved-conjectures/tree/609ed9a728d2caba4f83e21a77d3904af8f13852/results/exponential-spacings),
   December 31, 2026.
4. Y. Huang (GitHub user alvinhhh), [Where is a competitor most likely to
   finish?](https://github.com/alvinhhh/solved-conjectures/tree/c7668db9585154d6fc35e727bf3cce7a60f581f7/results/exponential-ranks),
   December 31, 2026.
5. T. Hu, F. Wang and Z. Zhu, [Stochastic comparisons and dependence of spacings from two samples of exponential random
   variables](https://doi.org/10.1080/03610920600672237), Communications in Statistics - Theory and Methods 35 (2006), 979-988.

## License and citation

Programs: MIT License. Note and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this
work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
