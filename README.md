# Postselection in monitored Haar circuits

For the specific one-dimensional circuit of PC-90011, at every fixed measurement probability $0<p<1$, the state produced by ignoring the record is **exactly fully separable with probability tending exponentially to one** over the fixed gates and mask. Thus its PPT entanglement vanishes, and the task's target for each pure trajectory can be tested using its Schmidt coefficients alone. [Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90011)

For an admissible pair, even the best single good record costs $\exp[\Theta(L^2)]$ repetitions. The same order holds when accepting any list of up to $\exp[o(L^2)]$ histories. At measurement rate $p=1/2$, a putative strategy that costs only $\exp[O(L)]$ must assign positive acceptance weight to more than $\exp[\alpha L^2]$ full histories for every fixed $\alpha<9/32$, with high probability. The optimal cost with unrestricted lists and the existence of an admissible pair remain open.

## Reproduction

Run both commands from this directory. The first uses exact Python fractions and combinatorics. The second uses NumPy and explicitly builds four-qubit Haar circuits, their density matrices and the Born branches.

~~~sh
python3 -I -B verify.py
python3 -B independent.py
~~~

[Exact checks](check_output.txt) · [Independent simulation](independent_output.txt) · [Audit](audit.md) · [Research log](log.md)

Jacob Damböck directed the project. OpenAI Codex (GPT-6) selected this specific problem, developed the bounds and drafted and checked the materials. The problem and earlier finite-depth ceilings and cost upper bounds were developed by the authors identified in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/300) and [previous solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/316).
