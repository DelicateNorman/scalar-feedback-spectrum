# Oscillating modes near vanishing field dimension

[34-page research note](proof.pdf) · [Source](proof.md) · [Research and correction record](log.md) · [Selected timed tool excerpts](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions to supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivations, computation, checks and writing. Research proposal, 18 December 2026. Text and data CC BY 4.0; code Apache-2.0.

**Open question, p. 33.** Does the count of distinct upper complex roots with real part at least 3/2 in the growth coordinate $\tau$ obey (36)? The cutoff is 1/2 in $z=\tau-1$. The prediction includes a subleading term, and counts just one root per conjugate pair.

For a short path through the proof proposals, use §§1–8 for the profile, §22 for the dimension, §§23 and 28 for the response including the displacement of the minimum, §§29–32 for the actual characteristic function and its bounded windows, and §33 for the comparison on growing windows. The unresolved step is global control of the actual determinant. No interchange of those limits is used to claim (36).

Two distinct physical approximations appear. Sections 1–21 describe fixed kinetic normalization and include a regulator comparison for local potentials. The open question involves the ordinary scalar LPA prime flow of §§22–33 with running normalization and the optimized Theta shape. It is **not** about the untruncated Ising model or the conjectural values at the four-derivative Lifshitz endpoint.

## Reproduction

Use Python 3.12 with gmpy2 (tested 2.3.2), SciPy (1.18.1) and NumPy (2.5.5). Run here without optimization flags.

```sh
python3 -Bu compare.py
python3 -Bu count.py
```

[compare.py](compare.py) · [sample output](compare.out). This combines two spectral calculations on matched backgrounds with real-mode checks. The parameter in the output called k is $\sqrt{\log(\sqrt e/f(0))}$, not RG time. Two examples give $\tau\approx1.403993319+1.605516742i$ and $1.551869726+1.349985612i$. Only the latter clears the real-part threshold. These examples involve shooting to finite endpoints. They are neither certified enclosures nor a count of the rest of the spectrum.

- [shoot.py](shoot.py) integrates $w=-\log f$ by local Taylor series, $w''=(w')^2+\epsilon y w'-w$. The right boundary uses zero mechanical energy as an approximation. It also integrates the frozen even perturbation and matches its logarithmic derivative to that of the exact odd mode at the right boundary.
- [feedback.py](feedback.py) treats the original linearized equation (24) and the moving-minimum derivative **before** simplification to (25). It propagates a homogeneous solution and a unit response, then uses the two boundary conditions to find the determinant. Taylor order, precision, terminal interval and step size can be varied. The complex seed uses $\tau$, not $z$.
- [transfer.py](transfer.py) reuses the background calculation with different numerical parameters. It uses a different spectral equation and far boundary. Instead of propagating two perturbations forward, solve for the response to $(X')^2$ in (30). Write $Y'=H Y+J$. With $m=(\log\rho)'$, the equations are $H'=z-mH-H^2$ and $(\rho J)'=-H\rho J-\rho(X')^2$. Start with zero derivative at each end, integrate towards the peak with a Runge–Kutta method and match there. This independently checks the signs and scale in the reduction. Absolute differences below $5\times10^{-12}$ were observed here. The displayed residual is the larger absolute component, not a rigorous error bar.

[count.py](count.py) · [sample output](count.out). This is a **comparison determinant only** calculation. It uses a phase condition and a separate argument count with extra resolution near the modulus crossing. At $H=512$ both give 26,635. The much larger phase-only runs are included to detect a missing factor of two in the predicted linear coefficient. They are a check of the algebra in §33. There is no computer verification here of the asymptotic statement for the true determinant.

The numerical controls are not part of the analytic proofs. The linked record includes changes in accuracy, the failed coarse-grid control and the correction in the linear term. To rebuild the note with Pandoc, pdfLaTeX, newtx and Source Sans Pro:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```
