# A Giant Component along a Connected Følner Exhaustion

Chengshuo Qiao, Zhijun Lu and Qirui Ying

## Manuscript

The file **connected-folner-giants.tex** contains the complete manuscript.
Both figures are drawn in TikZ and the references are included in the source.
To build the PDF, run the following commands in the directory containing
the TeX file.

    pdflatex -no-shell-escape -halt-on-error connected-folner-giants.tex
    pdflatex -no-shell-escape -halt-on-error connected-folner-giants.tex
    pdflatex -no-shell-escape -halt-on-error connected-folner-giants.tex

## Supplementary computations

Run the following command with Python 3.10 or later and the standard library.

    python finite_checks.py

The program prints the counts recorded in **finite_checks.json**.

* Section 3.1. The program compares ordinary site connectivity with connectivity of private vertices in the incidence representation on all 772 connected labeled simple graphs of order at most five. It checks 119,018 choices of a site configuration and a root across these graphs.
* Section 4.1. On the subdivided triangle, the program checks the event inclusion used in (4.4) on 194,400 configurations. It also records 30,336 instances with repeated contacts.
* Section 5.1. On a four-cycle, the program compares the two exposure orders for the event in (5.1) in the site and bond representations. It checks 48,560 combinations of the configuration, red set, source set and final field.

The arguments in the manuscript are self-contained with respect to these computations.
