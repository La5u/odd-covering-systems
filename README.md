# Every distinct odd covering system has a modulus divisible by 7

**Lasu Shin · Working preprint · 13 December 2026**

[Read the paper (PDF, 15 pages)](short.pdf) · [LaTeX source](main.tex) · [Verification appendix](shellcaps_spec.tex)

Let Q be the least common multiple of the moduli in a finite covering of the integers by residue classes with distinct odd moduli greater than one. This paper presents a computer-assisted proof that 7 divides Q. Together with the known divisibility by 45, this implies that 315 divides Q. Whether such a covering exists remains open.

Independent checks of the mathematical argument and the computation are welcome. Please [open an issue](https://github.com/La5u/odd-covering-systems/issues) with the relevant page or lemma, or the command, compiler version and output for a computation.

AI tools assisted with the proof development, code, writing and review. This working draft has not been peer reviewed.

## Verification guide

Start with [short.pdf](short.pdf), especially Sections 7–8 and Appendix A. All numerical inputs are here. The verification needs Linux, Bash, Python 3.10+ and GCC with C++20, OpenMP and unsigned 128-bit arithmetic. It uses no network, solver, external certificate or previous replay. The PDF build separately uses latexmk and BibTeX.

## Inspect a witness without compiling

    python3 -B verify.py --show 1526

This checks the placement tree and prints the tightest leaf. Read its five rows as the five mod-9 rows and its four columns as mod-5 columns. Witness 505 has threshold 8983. A leaf number or weight number is a one-based line number in its respective file.

## Check the proof

    sha256sum -c SHA256SUMS
    python3 -B tests.py
    DIRECT_LANES=3 ./verify.sh

One worker is the default. Choose one to four. Allow several hours. Begin independent verification in a fresh clone or extraction. After an interruption the same command resumes completed leaves in .run if the program, compiled binary and input hashes still match. Only use your own checkpoints. See replay.status for progress. A full success ends with

    PASS 1654 leaves, 322532 products

The script checks the ledger and all prime guards, reconstructs all chart axes and compares every assigned bound by exact rational equality. The C++ worker first counts the distinct products and checks positive live masses. It tries 64 direct rays, extending to 95 only at a point where the first estimate fails. Only leaves 354, 473, 1027, 1596, 1599, 1607 and 1618 used that extension in the construction. All unused savings are zero. The order of tied paths in the refinement heap can depend on the C++ standard library. Any mismatch requires examination.

## Try a smaller calculation

    ./verify.sh 1 1526 354
    ./verify.sh --try 1 ones
    ./verify.sh --try 1526 505

The first command verifies the ledger and the three selected leaves. The other commands are search tools. They assume the ledger, ignore the stored target ratio and do not write proof checkpoints. Try unit weights first, then a stored vector from a similar geometry. To test your own weights replace the last argument with twenty comma-separated integers followed by a comma and the threshold. Use entries from 0 to 10000 and a positive threshold occurring among the entries. A successful trial bounds the entire leaf. OPEN means the sufficient estimate failed at one point.

## Recover a witness without the weight table

For leaf 2 the five marks are 0,0 0,1 0,0 0,0 1,5. Run

    python3 -B find.py 0,0 0,1 0,0 0,0 1,5
    w=$(python3 -B find.py 0,0 0,1 0,0 0,0 1,5 | awk 'NR==2 {print $2}')
    ./verify.sh --try 2 "$w"

The second candidate equalizes the nominal mass of surviving blocks up to the weight ceiling. It matches row 2 including its threshold. The generator uses only the marks. Its constants were chosen empirically. The separate trial command needs the verification files. For other cases, try a previously successful weight from the same first five marks, then test the geometry candidates. These heuristics do not recover every witness.

## Scope and reproducibility

This shorter presentation uses the same numerical certificate and checker as the 20-page draft. The replay covered 1,652 leaves and then two repaired thresholds on leaves 37 and 69. Each unchanged leaf used identical inputs, and the two corrected leaves passed the same verifier. A fresh extraction checks all 1,654 in one run. The seven leaves listed above used 95 rays. All others used 64. The maximum is at leaf 1526.

Separate Lean checks cover selected finite lemmas only. They are outside this archive. The proof uses the quoted comparison results and the mathematical reduction in the paper.

The four inputs have the following SHA-256 digests. The bundled SHA256SUMS also includes the source files.

    2a522edaa557849e6ac58214c6eba8380263353ae68ff94926593390ce86aee3  leaves.txt
    3fb60585c310168bef298b3ef0438431fb6ac39a281d2b0d7f93871b88c0f8b3  weights.txt
    d8cb19d04570b92ee20cd541d48330417d4ae2da0e3ffb0a08952543a0dba3da  rays.dat
    33eba267498a215b387973a218845a869dc367ae5906a631cda9fd229a17bdac  ledger.dat

## Data layout

* leaves.txt contains the stage, section, nine position pairs in order 15, 45, 25, 27, 75, 135, 225, 405, 675, weight number, product count and ratio. Positions start at zero. An absent mark is -1,-1. For 405 the first index denotes the mod-27 subrow.
* weights.txt contains 587 distinct witnesses with the threshold last.
* rays.dat lists the header, diagonal and depth bounds, then 95 rays. Each ray has an index, amplitude, support size and triples of layer, bend and debit.
* ledger.dat lists the cofactor, zero-based ray index and allocated amplitude. A cofactor with no allocations has one row ending in 0 0.
* verify.py traverses the proof tree, constructs the two finite generator lists and checks results. core.cpp verifies the prices and computes the bounds. tests.py checks rejection of malformed inputs.

The finite computation assumes the mathematical reduction in the paper. It does not constitute a formalization of the theorem.
