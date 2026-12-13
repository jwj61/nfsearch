# nfsearch
Targeted number field searching

Programs were created for my own personal use.  The source code is full of artifacts of various features which may no longer be supported.

There are search programs for different degree fields, each in its own directory.

The find all primitive extensions of Q of the chosen degree with ramification patterns at primes as specified by the user.

Installation
============

In the directory you want, edit the Makefile to set paths to pari library and header files.  Also set the path for the Inputs directory (making it the full path to the Inputs directory in the same directory you are in).

To compile in degree 3, then run "make c3" (for degree 4, "make c4").

Running the program
===================

To search for degree 6 fields which are ramified at p and q (and only p and q), type
  c6 p q
You will be prompted for the ramification pattern at each prime.  Type the sequence of letters for the options you want.  (If the factorization of p in the desired field has invariants (e1,f1), ... (ek, fk), then the ramification pattern is the list of ei, each repeated fi times).

Note, if you want all primitive fields which are unramified outside a set, you may need to run the program multiple times since it does not allow you to pick "unramified" at any of the primes used when starting the program.

Options
=======

c3, c4, c5, c6, c7 and c8 accept these options before the primes:

  * -a searches all splitting types at every prime (ab in degree 3, abcd in degree 4, abcdef in degree 5, abcdefghij in degree 6, abcdefghijklmn in degree 7, a-u in degree 8), without prompting.  The primes must be on the command line.
  * -jN (or -j N) runs N processes in parallel.  The processes share out the values of A_n within each case (in degree 3, groups of congruence classes for A_2 instead, since A_n is the innermost coefficient there); the results go to the usual output and log files.
  * -s (c5, c6 and c7 only) finds only fields whose discriminant is a square.  Only the cases with an even discriminant exponent are used: in the input files at wild primes, only the congruences listed under an even d are loaded, and a tame splitting type whose exponent (the sum of (e-1)f) is odd is dropped.  A polynomial is kept only if its discriminant is a positive square (disc(f) = d_K times a square, so this holds exactly when d_K is a square).  Output goes to eSearch_... and the log to eQuintic.log, eSextic.log or eSeptic.log.  (The same mode is turned on by running the program under a name starting with "a", for example through a link ac5 -> c5.)

For example, "c6 -a -j16 2 3" searches every splitting type at 2 and 3 with 16 processes.

The standard searches by discriminant bound (c4-stand, c5-stand, c6-stand, c7-stand and eparc7-stand) take the option -jN in the same way, before or after their other arguments; for example "c6-stand -j16 1000000".  Negative numbers remain ordinary arguments.  c6-stand ignores -j in its counting mode (A1 < 0).

c4-tr (in 4) and c5-tr (in 5-pari) search for totally real quartic and quintic fields with discriminant at most B by Voight's method: the coefficients are chosen from the top down, and each one is bounded using Rolle's theorem (the roots of each derivative of f interlace those of the next) and the Laguerre-Samuelson interval for the roots.  Usage: "c4-tr [-jN] [-s] B" (c5-tr likewise).  With -s each keeps only fields whose discriminant is a perfect square.  Before the exact discriminant is computed, it is tested for being a square modulo 64, 63, 65 and the primes 11 to 47, from a precomputed form of the discriminant of the generic polynomial; this rejects nearly all polynomials.  Output goes to TRSearch_B, or to TRSquare_B with -s.  Both use Hunter's bound with the same slack as c4-stand and c5-stand.  So c4-tr, like c4-stand, finds every primitive field (A4, S4) but can miss imprimitive ones (C4, V4, D4), whose small elements may all lie in the quadratic subfield.  Quintic fields are all primitive, so c5-tr is complete.  The source, common-pari/c-main-tr.c, does not depend on the degree; 4/c4-main-tr.c and 5-pari/c5-main-tr.c are links to it.

What is the output?
===================

  * When the program starts, it creates a file "Current" which describes the current search.  It is mainly of use when a script is used to do many runs of the program.
  * As it runs, it adds polynomials, one per line, to a file "Search..." where the name of the file contains the information about which search was run.
  * When the program finishes, it adds a line to a log file called "Cubic.log", "Quartic.log", etc., depending on the degree of the search.  It contains some information on the run time of the program, and a little diagnostic information on how many polynomials were examined, and how many survived various tests.
  * The polynomials in the output file Search... have been put through polredabs, so typically a polynomial will appear multiple times.  It does not check that the polynomials hit the target exactly, so the user may need to filter those out after the fact.

After running the program, the results can be easily read into a gp session with "readvec", and then take "Set" of the list to remove repeats.

Speed-ups
=========

  * Before the exact discriminant is computed, each polynomial goes through a cheap modular test (common-pari/c-qfilter.c).  For a target field, disc(f) = d_K * (index)^2 and the exponent of each p in S in d_K is fixed by the current case, so disc(f) has a known square class.  For 24 primes q = 1 mod 4 outside S, the program checks that disc(f) is in that class modulo q (whenever q does not divide disc(f)).  The answer depends only on the innermost coefficient modulo q, so it is cached per residue for each innermost loop.  Almost all polynomials are rejected this way, and the exact discriminant is computed only for the rest.  The run summary on the screen reports how many polynomials the filter tested and rejected.
  * Because the filter uses the discriminant exponents of the current case, fields with a different exponent at some p in S are no longer found incidentally.  They are found in their own case when that case is searched.  The filter is turned off automatically in slop mode, and it can be removed entirely by compiling with -DNO_QFILTER.
  * In even degree, when A1 = 0 the search takes A3 >= 0 (alpha -> -alpha fixes A1 and negates A3).
  * In degrees 6 and 7, a_{n-3} is also bounded through the reciprocal roots: |a_{n-3}| <= |a_n| C(n,3) (S_{-1}/n)^3, where S_{-1} is Pohst's bound on the sum of |1/alpha|.

Degree 8
========

The directory 8-pari contains a search program for primitive octic fields, c8 (run "make" there).  It works like the others: "c8 p q ..." prompts for the ramification patterns at each prime (21 patterns, a-u, plus * for a named input file).

The options -a (all 21 patterns) and -jN work as for the other degrees (see Options above).

  * The coefficients are enumerated in the order A1, A2, A8, A3, ..., A7, with Hunter's T2 bound, Pohst's bounds on the power sums S3, ..., S7 and S_{-1}, S_{-2}, the bounds on A5 and A7 through the reciprocal roots, A3 >= 0 when A1 = 0, and the modular discriminant filter.
  * The local conditions at p = 2, 3, 5, 7 come from the input files in 8-pari/Inputs, generated with inputgen/inputgen.py.
  * For a tame pattern with no input file (every pattern at p >= 11, and the tame patterns at 3, 5, 7 whose files are missing or too large), the generic module common-pari/tgen.c supplies congruences mod p for any prime, like the hand-written functions of the lower degrees.  If the pattern has the index e exactly k_e times, the characteristic polynomials mod p are exactly the products of G_e(x)^e with G_e monic of degree k_e.  tgen leaves the first coefficients free, runs through every ramified part R, and solves f = 0 mod R for the remaining coefficients.  Its work per value of the free coefficients is p^(number of ramified parts), but this is a small part of a run (1-3% in c8 -a at p = 17 to 23; the modular filter takes about 90%).  The congruences are always imposed.  Setting the environment variable TGEN_MAXENUM=N turns on an old fallback: when p^(number of ramified parts) > N, no congruences are imposed and the filter only requires p | disc(f).  That enumerates every polynomial in the bounds and was far slower in every case measured (c8 -a 11 takes 0.1 s with congruences and over 900 s with N = 50, the former default).
  * As in the other degrees, the output is not filtered for primitivity or for the exact ramification pattern.

Sextics with group PSL2(5) or PGL2(5) by searching quintics
============================================================

mk56.py B writes the c5 commands for finding every sextic field with Galois group 6T12 = PSL2(5) or 6T14 = PGL2(5) whose root discriminant is at most B, using the quintic siblings of these fields (Cayley-Weber resolvent, S5 = PGL2(5)).

  * mk56.py 20 writes cases56_20.txt (one c5 command per line) and cases56_20.txt.gp.  Run the commands in a fresh directory; afterwards "gp -q cases56_20.txt.gp" in that directory keeps the A5 and S5 quintics, computes their sextic resolvents and lists the sextics with rd <= B, sorted by rd (also written to cases56_20.txt.out as [rd, group, polynomial, |disc|]).
  * --no-gp writes only the command file.  -o FILE names it (default cases56_<B>.txt).
  * --a5 is for 6T12 only: it keeps only cases with even discriminant exponents and runs c5 -s.  -j N sets the processes per c5 run, as for mkcases.py.
  * Cases.  At each prime, a case (a splitting type, and at a wild prime the quintic discriminant exponent a) is weighted by the smallest sextic discriminant exponent b of any quintic algebra over Q_p in that case.  A combination of cases is searched when the sum of b log p is at most 6 log B.  For tame p, b comes from the cycle type of inertia (types a-f give b = 4, 3, 5, 4, 2, 3).  For p = 2, 3, 5, b is computed in gp (sib56.gp) for all 113, 57 and 51 quintic algebras over Q_p from the local field database, and cached in sib56_local.json.  Since b <= 3a and a <= b, this is much sharper than searching all quintics with |d| <= B^6.
  * The program warns when a wild case that is needed has no block in its input file.  5-pari/Inputs/input5_22.2 used to lack d = 6, which occurs (2-adic type e, a = 6, b >= 6); it was regenerated on 2026-12-13 with inputgen/inputgen.py --deg 5 --prime 2 --pattern 2,2 (blocks d = 4, 5, 6 at c = 3; the old file is kept as input5_22.2.old).
