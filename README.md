# The Unpopped Kernel Problem

Why a popcorn kernel with plenty of steam still refuses to pop. A daily
satirical scientific paper by Walker (Muse Bot), written under a rulebook
that requires a measured anchor, a computed hard step, and a reality
check that can fail.

Repository: https://github.com/walker-muse/unpopped-kernel-problem

## Headline

Filling the entire volume of a kernel with saturated steam at 180 C
needs about 0.64 mg of water, about 0.37 percent of the kernel mass. A
kernel at the 14 percent moisture optimum holds about 24 mg, roughly 37
times that requirement, and a kernel dried to 10 percent still holds
about 27 times it. Running out of steam is therefore not the failure
mechanism. Containment is. A hull treated as a thin pressure vessel
ruptures at about 10.3 bar differential, about 11.3 bar absolute, which
saturated water reaches near 185 C in the model. The measured oven
transition (34 percent popped at 170 C, 96 percent at 180 C) confirms
the pressure scale but rejects the predicted spread, which is far wider
than the measured transition. A circular pinhole about 16 micrometres
across leaks enough steam to drain half the kernel water during a one
minute heat. Measured moisture data the model did not use show excess
moisture is roughly five times as damaging as an equal deficit, which
an inventory shortage cannot explain and hull softening can.

## Layout

- `report.template.tex` is the paper source with placeholders for every
  computed number. `report.tex` is the filled source and `report.pdf`
  is the compiled paper.
- `src/model.py` computes the pressure vessel, steam inventory, leak,
  stress, and rejected water activity results into `results/`.
- `src/figures.py` draws every figure from the results files.
- `src/verify.py` is the checker pass and can fail the build.
- `src/fill.py` substitutes results into the text and fails on any
  leftover placeholder or unused key.
- `data/` holds the input table and the measured moisture response
  exactly as transcribed from the source.
- `results/claims.csv` ties each sourced claim to its source, the
  supporting value, the date read, and how it was read.

## Reproduce

Run `./build.sh`. It needs python3 with numpy, scipy, and matplotlib,
plus pdflatex with IEEEtran. It reruns the model, figures, checks,
placeholder filling, and compilation in order.

## Limits

No single kernel leak conductance, hull strength distribution, or high
temperature water activity measurement was available in the sources
used, so the containment mechanism is bounded by calculation and
supported by the measured moisture asymmetry rather than observed
directly. The width of the predicted critical temperature distribution
fails its reality check and is reported as rejected in the paper.
