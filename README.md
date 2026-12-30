# Shaping a wave at the speed limit

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

[Proof](proof.pdf) · [Text](proof.md) · [Log](log.md) · [Selected actions](actions.jsonl)

With each nearest-neighbor coupling bounded independently, does the fastest exact transfer time on an $n$-bond chain have a well-defined coefficient of $n^{1/3}$ after subtracting $n/2$? We prove a positive lower bound and an upper bound strictly below the best coefficient for the repeated translations defined in Section 4.

## Running the checks

Use Python 3. The first check uses the standard library only. The independent checks additionally use NumPy, SciPy and SymPy. Tested versions are Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and SymPy 1.14.0.

~~~sh
python3 -B verify.py
python3 -m pip install numpy scipy sympy
sh run.sh
~~~

Compare with [output.txt](output.txt). The integration errors can vary slightly across platforms.

* [bounds.json](bounds.json) stores the coefficients of $10^5 P$ and the eight integer rows from Section 3, in ascending order of degree.
* [verify.py](verify.py) checks the slope, endpoint, exact row entries and positivity by integer arithmetic. It changes each of the 96 entries in turn, then tests three changed comparison curves with regenerated rows.
* [independent.py](independent.py) differentiates the polynomial in the manuscript and reconstructs each row by exact interpolation at twelve integers. It checks the strip minimum, the cell boundary calculation and the deformation identities symbolically. It also integrates the finite-chain amplitude equation for five strip protocols from Section 4 using the adjusted currents and endpoint collection. It tests the controls at every evaluation of the right hand side and compares the integrated state with the prescribed amplitudes at four points per step, including each step endpoint.
* [run.sh](run.sh) runs both scripts. Only the comparison curve uses a finite certificate in the proof. The variable-shape construction is analytic, with no claim on a numerical threshold for its strict improvement.

## Typesetting

With Pandoc, pdfLaTeX, TeX Live, NewTX and Source Sans, rebuild from [proof.md](proof.md) and [layout.tex](layout.tex).

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, verification, computation and writing. The accompanying activity record is partial.
