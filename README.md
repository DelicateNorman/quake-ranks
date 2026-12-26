# Magnitude cutoffs and earthquake clustering

[Read the 17-page note](proof.pdf) · [Markdown](proof.md) · [Sources and checks](log.md) · [Selected technical trace](trace.jsonl)

If a larger earthquake is more likely to have large **children**, is it also more likely to have a large **next neighbor in time**? In the stationary model of [Spassiani and Sebastiani](https://arxiv.org/abs/1504.05868v1) these questions can have opposite answers, even with a hard cutoff and no time-dependent masking.

At each cutoff rank events again. Compare the probability that **both** of two successive events are in the top fifth to 1/25. We give a family with signs positive, negative and positive at increasing cutoffs. Can another choice of fixed parameters give negative, positive and negative? The latter question is open in this note.

![Bounds on the fixed-cut limiting signal, with separate high-cut conclusion](thresholds.png)

## Reproduction

With Python 3.11+ in this directory, no external packages needed:

```
python3 -B limit.py signs.json
python3 -B reject.py
```

The checker accepts strict outer intervals in [signs.json](signs.json) for the Section 10 calculation. It uses rational arithmetic through the acceptance decision. Machin's identity and alternate arctangent bounds give pi; scaled integer square roots enclose the radical. The atanh series at 1/3 bounds log 2. For the delay transform, multiply the alternating series for the integral of exp(-b t²) on [0,1] by 2b, subtract that from the square root of pi times b (i.e. sqrt(pi b)), and use a geometric bound on the tail of exp(b). There are 36 terms per expansion before the tail. Only the display converts to floats. Expect PASS for the intervals and 17 rejections for the controls.

The checker covers **limiting** coefficients for Theorem A at the stated two cuts. It does not certify the analytic reduction, a finite parameter point, or a solution to the question. Sections 10 and 11 include an alternative proof of the signs using very loose bounds.

## Independent checks and figure

With mpmath, NumPy, SciPy and Matplotlib available:

```
python3 -B crosscheck.py
python3 -B plot.py
```

The first program integrates over the direct parent's rank and the maximum among its ancestors. It also uses the inverse delay distribution and checks a 48-node discretization of the signed reproduction operator for 12 cases. Numerical diagnostics only. The plot uses the envelope in (12) and the scaled complementary error function. It does not join the two different limits.

Build the PDF with Pandoc and TeX Live (including newtx, sourcesanspro, needspace, titlesec and fancyhdr):

```
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST): equal proposer contributions, including guidance and computing resources. Tools included OpenAI Codex (gpt-6.3-astra xhigh); see [log](log.md).
