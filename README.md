# Word Design for DNA Computing on Surfaces

This is a solution to homework for Propositional and Predicate Logic (NAIL062). The provided Python code encodes, solves, and decodes the DNA word design problem via reduction to SAT (i.e. propositional logic formula).

This README and code was heavily inspired by solution of [15 sliding puzzle](https://gitlab.mff.cuni.cz/svancaj/logika_SAT_example) problem by RNDr. Jiří Švancara, Ph.D. 

The SAT solver used is [Glucose](https://www.labri.fr/perso/lsimon/research/glucose/), more specifically [Glucose 4.2.1](https://github.com/audemard/glucose/releases/tag/4.2.1).

The Python script and SAT solver are assumed to work on UNIX-based systems. In case you prefer using Windows, we recommend using WSL.

The DNA word design problem is an optimization problem (i.e. try to find as many words as possible), however, SAT is a decision problem. Therefore, we transfer the problem into a decision problem for a specific number of words. To find the maximum number of words, one has to solve a sequence of decision problems with different numbers of words.

# Documentation

## Problem description

The problem has its roots in Bioinformatics and Coding Theory. The goal is to find as large a set $S$ of words of length 8 over the alphabet $W = \{A,C,G,T\}$ as possible, such that the following conditions hold:

- Each word in $S$ has exactly 4 symbols from $\{C,G\}$.
- Each pair of distinct words in $S$ differs in at least 4 positions.
- For each pair of words $x,y$ in $S$ (where $x$ and $y$ may be identical), $x^R$ and $y^C$ differ in at least 4 positions.

Here, $x^R$ is the reverse of word $x$ and $y^C$ is the Watson-Crick complement of word $y$, where A is replaced by T and vice versa, and C is replaced by G and vice versa.

More information about the problem may be found [online](https://www.csplib.org/Problems/prob033/).

An example of a valid input format is:

```
10
```

where the first line is the number of DNA words to be found.

## Encoding

The problem is encoded using four sets of variables.

Variables $X(i,p,b)$ represent that word $i$ contains symbol $b$ at position $p$.

Variables $GC(i,p)$ represent that word $i$ contains either C or G at position $p$.

Variables $Diff(i,j,p)$ indicate that words $i$ and $j$ are required to differ at position $p$.

Variables $RC(i,j,p)$ indicate that the reversed word $i$ and the complemented word $j$ are required to differ at position $p$.

Let $k$ be the number of words to be found. Words are indexed from $0$ to $k-1$ and positions from $0$ to $7$.

To represent the decision problem of whether there exists a set of $k$ DNA words satisfying all three conditions, we use the following constraints:

- There is at least one symbol at each position of each word.

  $$\bigvee_{b\in W}X(i,p,b)$$

  for each $i$ and $p$.

- There is at most one symbol at each position of each word.

  $$\bigwedge_{b_1<b_2}(\neg X(i,p,b_1)\vee\neg X(i,p,b_2))$$

  for each $i$ and $p$, and any ordering of the symbols.

- A position contains either C or G if and only if the corresponding $GC$ variable is true.

  $$GC(i,p)\iff(X(i,p,C)\vee X(i,p,G))$$

  for each $i$ and $p$.

  This is represented by the following CNF clauses:

  $$(\neg GC(i,p)\vee X(i,p,C)\vee X(i,p,G))$$

  $$(GC(i,p)\vee\neg X(i,p,C))$$

  $$(GC(i,p)\vee\neg X(i,p,G))$$

- Each word contains exactly 4 symbols from $\{C,G\}$.

  There are at most 4 true $GC$ variables:

  $$\bigwedge_{\substack{P\subseteq\{0,\ldots,7\}\\|P|=5}}\left(\bigvee_{p\in P}\neg GC(i,p)\right)$$

  and at least 4 true $GC$ variables:

  $$\bigwedge_{\substack{P\subseteq\{0,\ldots,7\}\\|P|=5}}\left(\bigvee_{p\in P}GC(i,p)\right)$$

  for each $i$.

- If two words are required to differ at a position, they cannot contain the same symbol at that position.

  $$Diff(i,j,p)\implies\bigwedge_{b\in W}\neg(X(i,p,b)\wedge X(j,p,b))$$

  for each $i<j$ and $p$.

  This is represented in CNF as:

  $$\bigwedge_{b\in W}(\neg Diff(i,j,p)\vee\neg X(i,p,b)\vee\neg X(j,p,b))$$

- Each pair of distinct words differs in at least 4 positions.

  $$\bigwedge_{\substack{P\subseteq\{0,\ldots,7\}\\|P|=5}}\left(\bigvee_{p\in P}Diff(i,j,p)\right)$$

  for each $i<j$.

- If the reverse of word $i$ and the complement of word $j$ are required to differ at position $p$, the original symbols at the corresponding positions cannot be complementary.

  $$RC(i,j,p)\implies\bigwedge_{b\in W}\neg(X(i,7-p,b)\wedge X(j,p,\overline{b}))$$

  where $\overline{b}$ is the Watson-Crick complement of symbol $b$.

  This is represented in CNF as:

  $$\bigwedge_{b\in W}(\neg RC(i,j,p)\vee\neg X(i,7-p,b)\vee\neg X(j,p,\overline{b}))$$

  for each $i\leq j$ and $p$.

- The reverse and complement of any two words differ in at least 4 positions.

  $$\bigwedge_{\substack{P\subseteq\{0,\ldots,7\}\\|P|=5}}\left(\bigvee_{p\in P}RC(i,j,p)\right)$$

  for each $i\leq j$.

  Note that, unlike the previous distance condition, a word must also be compared with itself.

Note that the variables $Diff(i,j,p)$ and $RC(i,j,p)$ do not necessarily represent all positions at which two words differ. However, whenever one of these variables is true, the corresponding symbols must differ. Since at least 4 such variables must be true, the required distance is satisfied.

## User documentation

Basic usage:

```
word_design_for_dna.py [-h] [-i INPUT] [-o OUTPUT] [-s SOLVER] [-v {0,1}]
```

Command-line options:

- `-h`, `--help`: Show a help message and exit.
- `-i INPUT`, `--input INPUT`: The instance file. Default: "input.in".
- `-o OUTPUT`, `--output OUTPUT`: Output file for the DIMACS format (i.e. the CNF formula).
- `-s SOLVER`, `--solver SOLVER`: The SAT solver to be used.
- `-v {0,1}`, `--verb {0,1}`: Verbosity of the SAT solver used.

The resulting DNA words are printed to the standard output. The solution is subsequently validated by checking all three conditions of the original problem.

## Example instances

The input instances contain a single integer representing the number of DNA words to be found.

For example, to find 10 DNA words, create an input file containing the number 10 and run:

```
python3 word_design_for_dna.py -i input.in
```

## Experiments

Experiments were run on AMD Ryzen AI 7 350 w/ Radeon 860M CPU and 15 GB RAM on Ubuntu inside WSL2 (Windows 11). Time was measured using Python's `time.perf_counter()`.

We focus on the number of DNA words to be found and modulate this parameter. A time limit of 300 seconds was used for each instance.

![A plot of the results](plot.jpg)

Instances with higher number of DNA words than 70 took longer than 300 seconds. This does not imply that the instances are unsatisfiable.
