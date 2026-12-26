# The faintest spherical annihilation signal

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) · Equal proposer credit · 26 December 2026

[Research note](proof.pdf) · [Source](proof.tex) · [Mass crossing and aperture illustration](crossing.png)

Does a uniform distribution on all bound phase-space states minimize the projected dark matter annihilation integral in every centered aperture? We prove this in the isotropic subclass, and prove a sharp bound with a stability gap for the full sphere even with a radial preference. The simultaneous finite-aperture and anisotropic case is the open question.

## Reproduction

In a fresh Python 3.12 environment, install the tested versions and run

~~~sh
python3 -m pip install python-flint==0.9.0 numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
sh run.sh
~~~

- [verify.py](verify.py) needs only python-flint. It verifies the constant in the coercive inequality, two regular radial solutions, the full-sphere integral, bounds on an auxiliary weight and an example in which the mass curves cross. See Sections 4–8 of the note for the mathematical reduction and coverage argument. The test fails if an interval comparison is inconclusive. It includes seven deliberately altered inputs.
- [independent.py](independent.py) solves a two-point boundary problem by floating-point collocation. It compares two projections of each profile at five apertures.
- [output.txt](output.txt) records a reference run. Last printed digits may depend on the platform. No network access or user data are needed to run the checks.
- [figure.py](figure.py) regenerates the illustration with **python3 -B figure.py**. To rebuild the included paper use **latexmk -pdf proof.tex** with TeX, newtx and the other packages in the source.

Consult [the audit](audit.md) for evidence and limitations, and [the development record](log.md) for selected technical inputs. Materials released under CC BY 4.0.
