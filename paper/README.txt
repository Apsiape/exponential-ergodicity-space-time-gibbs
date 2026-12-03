Exponential ergodicity and the space-time Gibbs states of one-dimensional probabilistic cellular automata
Seth Douglas and Nidhal Mghirbi
Version 1.3.0, December 2026

Build: python -B build.py [--build-dir NEW_OR_EMPTY_DIRECTORY]
Requires Python 3, pdflatex and the LaTeX packages named in main.tex. No BibTeX run is needed;
the bibliography is inline. The build runs pdflatex three times without shell escape and rejects
warnings, unresolved references and overfull or underfull boxes.
main.pdf is the compiled preprint (69 pages). main.tex is the complete source in one file.
abstract.txt is the abstract as plain text.
Some recent LaTeX releases apply a first-aid patch to cleveref (hook chunk firstaid/cleveref) that
names every theorem-like environment "Theorem" in cross-references. build.py removes that patch
for the run; with plain "pdflatex main.tex" such releases may print "Theorem" where the paper
means Proposition, Lemma or Corollary. The mathematics is unaffected either way.
The subdirectory programs/ holds the program behind Table 2 and its recorded outputs
(see Appendix A of the paper).
No publication or submission is performed by the build.
