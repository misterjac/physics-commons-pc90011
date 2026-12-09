# The unselected state and the cost of accepting a short list of records

Use the open chain, two-layer brickwork step, Bernoulli measurement masks, Haar gates and product input of PC-90011. There are $L$ steps on $L$ qubits; $L$ is even. Each repeated preparation uses the same fixed gates and mask. All probabilities of a complete outcome record $m$, denoted by $p_m$, are Born probabilities for that fixed circuit. Probability statements about typical circuits average over independently drawn gates and masks. Logs are natural. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90011) · [Earlier entanglement ceilings and cost upper bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/316)

For every fixed $0<p<1$ we prove two results.

* With probability $1-\exp[-\Omega_p(L)]$, discarding the complete record leaves an **exactly fully separable** state. In particular the reference entanglement in the admissibility criterion is exactly zero on this event.
* For every admissible pair $(p,r)$, the optimal negative log success probability among strategies accepting at most $\exp[o(L^2)]$ distinct full records has order $L^2$ with probability tending to one. More generally, to have even $\exp[-O(L)]$ success probability one must accept records from a list of exponential rate at least $p(14-p)/24$ on the $L^2$ scale. This obstruction also allows fractional acceptance.

These statements remove the reference entanglement from the typical-circuit test and identify a cost regime exactly. They leave open the existence of an admissible pair and the cost of unrestricted mixing over an area-exponential list of records.

## 1. A two-ended estimate in the Pauli basis

Set $D=2^L$, and write $\bar\rho=D^{-1}(I+\sum_{P\ne I}r_P P)$ for the output state averaged over outcomes, where $r_P=\operatorname{Tr}P\bar\rho$. Fixing the mask, a discarded measurement is a dephasing channel. Write $w(P)$ for the number of nonidentity factors.

The Haar second-moment walk on Pauli strings updates an identity pair to itself and a nonidentity pair to one of the 15 nonidentity two-site strings uniformly. Indeed the traceless adjoint representation has isotropic second moment. For a fixed output Pauli on a pair, two distinct input coefficients have zero cross term in the Haar average. With a fixed complementary Pauli string this gives an update for its squared coefficients. Applying independent gates successively therefore gives a classical transfer rule for the expected squares. End sites untouched in the second layer were updated by the first, which covers every site. [Pauli-string second-moment transition, Brown and Fawzi](https://arxiv.org/abs/1307.0632) · [Related noisy-circuit Pauli propagation](https://arxiv.org/abs/2501.13101)

Conditional on the support update of a nonidentity pair, its nonidentity letters are independent uniform choices from $X,Y,Z$. The law of the *next support* depends only on whether each input pair has a nonidentity, independent of its nonidentity letters. At the end of each full step, conditional on the support history, all occupied terminal letters are independent uniform choices. This holds also at the boundary, since the first layer refreshes both endpoints. Averaging the mask then multiplies the squared weight by $\lambda^{k_s}$, where $\lambda=1-2p/3$ and $k_s$ is the support size just before measurement at step $s$. Equivalently, evolve the support without killing, with pair transitions $00\to00$ and any occupied pair to $10,01,11$ with respective probabilities $1/5,1/5,3/5$, multiplying each path weight by $\lambda^{\sum_s k_s}$. This representation sums over final letters whenever the terminal test depends only on support. The product input has one unit squared coefficient on the $I,Z$ string for each support.

For every nonempty support path, each occupied input site has an occupied descendant after each successive gate, and each occupied output site has an occupied ancestor. In $s$ steps such paths travel at most $2s$ sites. Hence
$$
 k_s\ge \frac{k_0}{4s+1},\qquad
 k_s\ge \frac{k_L}{4(L-s)+1},\qquad k_s\ge1 .
$$
Choose $h\le L/2$ and $H_h=\sum_{s=1}^h(4s+1)^{-1}$. On the first $h$ steps use the first bound, on the last $h$ the second, and on the remaining steps the third. The sum for the last $h$ steps, which includes $s=L$, is at least $H_h$. Every nonidentity path obeys
$$
 \sum_{s=1}^L k_s\ \ge\ L-2h+H_h(k_0+k_L).
$$

Set $u=\lambda^{H_h}$ and $S=\sum_{P\ne I}|r_P|$. The stochastic transfer and the path bound give
$$
 \sum_{P\ne I}u^{-w(P)}\mathbb E r_P^2
 \le \lambda^{L-2h}\sum_{k\ge1}{L\choose k}u^k
 \le\lambda^{L-2h}(1+u)^L .
$$
Apply weighted Cauchy–Schwarz to $S$, then Jensen's inequality for the square root. Since $\sum_P u^{w(P)}=(1+3u)^L$,
$$
 \mathbb E S\le \lambda^{(L-2h)/2}
       \big[(1+3u)(1+u)\big]^{L/2}.
$$
With $h=\lfloor\sqrt L\rfloor$ capped at $\lfloor L/2\rfloor$, $u\to0$, and $\limsup L^{-1}\log\mathbb E S\le\tfrac12\log\lambda<0$. In particular for any $0<c<-\tfrac12\log\lambda$, the probability of $S>e^{-cL}$ is exponentially small for all sufficiently large $L$. This is an asymptotic bound for fixed $p$.

When $S\le1$, decompose the actual fixed-circuit state into $I/D$ with weight $1-S$ and the states $(I+\operatorname{sgn}(r_P)P)/D$ with weights $|r_P|$. Each component is diagonal in a product basis and separable across all sites. This proves the claimed exact separability. Further, every eigenvalue of $D\bar\rho$ is between $1-S$ and $1+S$.

For a pure trajectory with Schmidt singular values $s_i$, the task's PPT entanglement is $2\log\sum_i s_i$. In Schmidt coordinates, $X=(\sum_i s_i)\sum_i s_i|ii\rangle\langle ii|$ is PPT and dominates the pure state by Cauchy–Schwarz. Conversely the positive witness $W=|\Omega\rangle\langle\Omega|$, $|\Omega\rangle=\sum_i|ii\rangle$, obeys $W^{T_B}\preceq I$ since it gives a swap on the Schmidt supports. Any feasible $X$ thus has trace at least $\operatorname{Tr}W\rho=(\sum_i s_i)^2$. With exponentially high probability the admissibility event is precisely that trajectories with this Rényi-$1/2$ entropy at least $rL$ have Born mass at least one half.

## 2. A moment bound for complete records

For any real $s>1$, let $Z_s=\sum_m p_m^s$. Condition on the entire mask. In the last gate layer of every step count the disjoint two-qubit bonds on which exactly one site is measured ($N_1$) or both sites are measured ($N_2$). We may discard the two endpoints from these counts. There are $B=L(L/2-1)$ bond-time locations.

A measured pair is equivalent to an independent Haar gate followed by an orthogonal measurement with blocks of equal rank $d=2$ or $d=1$, respectively, in dimension four. For every fixed two-qubit density matrix, the expected sum of the $s$th powers of its outcome probabilities is at most the value for a pure input. This follows by convexity after decomposing the density matrix into pure states. For a pure input, Haar coordinates are normalized independent complex Gaussians. The block probability consequently has the beta distribution with parameters $d,4-d$. Integrating its $s$th moment and multiplying by $4/d$ gives the respective factors
$$
 g_1(s)=\frac{12}{(s+2)(s+3)},\qquad
 g_2(s)=\frac{24}{(s+1)(s+2)(s+3)} .
$$

Reveal disjoint pairs sequentially within each last layer, moving their commuting measurements next to their gates. Conditional on the past outcomes and previously revealed gates, the next pair can be in an arbitrary mixed state, but its gate is fresh. For any one past record the expected sum of powered probabilities of its children is bounded by the parent's powered probability times the indicated factor. The same gate is used for all branches; linearity of the sum makes independence between branches unnecessary. Uncounted endpoint measurements contribute at most one. Iteration over gates and layers yields the fixed-mask bound
$$
 \mathbb E_{\rm gates}[Z_s\mid{\rm mask}]
 \le g_1(s)^{N_1}g_2(s)^{N_2}.
$$
For typical masks, $N_1/L^2\to p(1-p)$ and $N_2/L^2\to p^2/2$ in probability by independence. For every fixed $\delta>0$, Markov's inequality and elementary binomial concentration therefore imply, except with probability $\exp[-\Omega_{p,s,\delta}(L^2)]$ for large $L$,
$$
 Z_s\le \exp\big[-(A_s(p)-\delta)L^2\big],\qquad
 A_s(p)=p(1-p)\log(1/g_1(s))+(p^2/2)\log(1/g_2(s)).
$$

## 3. What the bound implies for postselection

The largest single-record probability is at most $Z_s^{1/s}$. When the good trajectories have Born mass at least $1/2$, there is a good record of probability at least $2^{-M-1}$, where $M\le L^2$ is the number of selected individual measurements. Keeping just that record meets the target. For every admissible pair these upper and lower bounds on single-record probability hold together with probability tending to one. Thus its optimal preparation cost has logarithm $\Theta(L^2)$.

More generally, any acceptance weights supported on at most $K$ complete records satisfy $P(w)\le K^{1-1/s} Z_s^{1/s}$ by Hölder's inequality and $0\le w_m\le1$. This inequality holds simultaneously for every list, including lists chosen after the gates and masks are known. With $1\le K=\exp[o(L^2)]$ the same two-sided order follows whenever the pair is admissible. It also bounds the effective list size by replacing $K$ with $\sum_m w_m^{s/(s-1)}$ in the same inequality.

Differentiation at $s=1$ gives
$$
 \lim_{s\downarrow1}\frac{A_s(p)}{s-1}
 =p(1-p)(1/3+1/4)+(p^2/2)(1/2+1/3+1/4)
 =\frac{p(14-p)}{24}.
$$
For any fixed $\alpha$ strictly below this value, choose a fixed $s>1$ sufficiently close to one and then a small fixed $\delta>0$. Every list of size at most $e^{\alpha L^2}$ then has success probability at most $e^{-c L^2}$ for some $c>0$, with the circuit failure probability exponentially small on the $L^2$ scale. In particular, if success is at least $e^{-CL}$ for fixed $C$, the number of records receiving positive weight exceeds $e^{\alpha L^2}$ for every such $\alpha$ with probability tending to one. At $p=1/2$ the rate floor is $9/32$ nats per $L^2$. A record is a full classical history; many histories can end in the same density matrix. This bound alone does not determine the success probability when arbitrary lists are allowed.
