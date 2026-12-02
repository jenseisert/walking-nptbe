# Walking the set of NPT bound entangled states

**Jens Eisert**

This repository accompanies the informal working note
*Walking the set of NPT bound entangled states*.

The note connects the recent fixed-reference certificate for NPT bound
entanglement introduced by Islam Faisal with the earlier extension programme
of Fernando Brandao and Jens Eisert. It develops continuous deformations and
dimension-sensitive constructions, gives explicit examples in local
dimensions eight, seven, and three, and explains why the same certificate
also implies zero two-way distillable secret key.

## Status

This is an informal working note, made available to document the calculations,
their chronology, and their relation to earlier work. It is not an arXiv
submission. The arguments and computational certificates should be read
together with the PDF in this repository.

## Main results

The note contains:

- a fixed-reference Choi certificate stable under tensor products;
- continuous families of certified NPT bound entangled states in local
  dimension eight;
- a reoptimised exact dimension-eight Werner-state example;
- explicit constructions in local dimensions seven and three;
- a connection with the earlier symmetric-extension programme; and
- the implication that the certified states have zero two-way distillable
  secret key.

## Repository contents

- `WalkingNPTBE.pdf` â the working note;
- `WalkingNPTBE.tex` â LaTeX source, if included;
- `verification/check_faisal_certificate_exact.py` â exact rational checks for
  the original dimension-eight certificate and its deformation; and
- `verification/check_stronger_d8_certificate_exact.py` â exact rational
  checks for the reoptimised dimension-eight state
  \((250 I-33F)/15736\).

The two Python programs use only the Python standard library. They do not rely
on floating-point optimisation or external numerical packages.

## Running the verification

From the repository root, run

```bash
python3 verification/check_faisal_certificate_exact.py
python3 verification/check_stronger_d8_certificate_exact.py
```

Both programs print a report and terminate with an assertion error if an exact
certificate condition fails.

The scripts included here verify the dimension-eight certificate calculations.
The exact data and analytical reductions for the lower-dimensional examples
are given in the appendices of the working note; they are not covered in full
by these two scripts.

## Attribution and related work

The central breakthrough and fixed-reference method are due to Islam Faisal:

- Islam Faisal, *Bound Entanglement with Negative Partial Transpose Exists in
  Every Local Dimension at Least Three*,
  [arXiv:2611.34921](https://arxiv.org/abs/2611.34921).

Fernando Brandao privately communicated an original two-qutrit construction;
the qutrit example in this note is a variant of that construction. Carlos
Bravo-Prieto contributed the connection to zero two-way distillable secret
key. Both are warmly acknowledged.

Closely related working notes and verification material include:

- Sirui Lu, Barbara Kraus, and Ignacio Cirac,
  *NPT bound entanglement in any local dimension d >= 3*,
  [GitHub repository](https://github.com/LionSR/NPTEnt);
- Gelo Noel M. Tabia and Min-Hsiu Hsieh,
  *NPT entanglement with zero distillable key in local dimensions three
  through seven*,
  [GitHub repository](https://github.com/gelonoel/npt-zero-key).

## Use of generative AI

This project was prepared with substantial assistance from ChatGPT 6.1. The
model was used to explore examples, develop and check proof steps, write Python
verification scripts, and revise the exposition. Jens Eisert worked through
the arguments, connected them to the earlier extension programme, and takes
responsibility for the claims made in the note.

The working note contains a fuller account of the chronology, attribution, and
use of generative-AI tools.

## Citation

Until a more formal publication is available, please cite this repository as
an informal working note. After the repository is public, replace `USERNAME`
below by the actual GitHub account name.

```bibtex
@misc{EisertWalkingNPTBE2026,
  author       = {Jens Eisert},
  title        = {Walking the set of NPT bound entangled states},
  year         = {2026},
  howpublished = {Informal working note},
  url          = {https://github.com/USERNAME/walking-nptbe}
}
```
