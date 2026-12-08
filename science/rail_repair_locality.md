# Local repair and the excitation cost of a rail memory

Suppose the data enter each noise layer in a prescribed code subspace of $`r`$ one-excitation groups. Each group is one quantum share, erased independently with probability $`0\lt p\lt 1/2`$. All additional registers crossing a layer are jointly classical. Here $`D`$ counts the noise layers, $`F_e`$ denotes the recovered Bell fidelity, and half-diamond error $`\epsilon`$ implies $`F_e\ge1-\epsilon`$. The codes and groupings can change on a predetermined schedule. Gap controls are unrestricted for this converse. For an isometric encoder $`V`$, share $`i`$ has a **repair neighborhood** $`N_i`$ if, after erasing $`i`$, a channel on $`N_i`$ can restore the entire encoded state, including its correlations with an arbitrary reference, leaving the other shares untouched. This is the local repair property studied by Golowich and Guruswami. [Quantum Locally Recoverable Codes](https://arxiv.org/abs/2311.08653)

Write $`q=2\sqrt{p(1-p)}`$ and $`A=-\ln q`$. Suppose that every share has a repair neighborhood of at most $`k\ge1`$ other shares at every layer. The neighborhoods may overlap arbitrarily. At qubit half-diamond error $`\epsilon\le\epsilon_0\lt 1/2`$, a necessary condition is

```math
 A\!\left[r-2^{1-k}\left\lfloor\frac{r}{4(k+1)}\right\rfloor\right]
 +\tfrac12\ln r\ \ge\ \ln(D/\epsilon)-O_{p,\epsilon_0}(1).
 \qquad\text{(RL1)}
```

For example, fixing $`k=2`$ increases the necessary leading excitation coefficient by at least a factor $`24/23`$. Any fixed $`k`$ incurs a positive fractional penalty. Attaining the [unrestricted fixed-count law](rail_excitations.md) $`r=[\ln(D/\epsilon)-\tfrac12\ln\ln(D/\epsilon)+O(1)]/A`$ forces $`2^k(k+1)=\Omega(r)`$, or

```math
 k\ \ge\ \log_2 r-\log_2\log_2 r-O(1).
 \qquad\text{(RL2)}
```

The same conclusions hold if the local repair hypothesis applies on a fixed positive fraction of the rounds. The constants can depend on that fraction and, for (RL2), the allowed additive error in the unrestricted count.

## Complementary receivers from a local repair

Let $`P`$ be the pivot share, $`N`$ its neighbors and $`O`$ all other shares. Prepare the pure encoded Choi state with reference $`R`$. Erasing $`P`$ and recovering by acting on $`N`$ alone implies, by data processing in both directions, $`I(PN:RO)=I(N:RO)`$. By purity their difference equals $`I(P:RO)`$. Thus the reduced state on $`PRO`$ equals $`\tau_P\otimes\rho_{RO}`$, for a fixed $`\tau_P`$. The Choi identity proves the corresponding channel identity for all code inputs. A receiver holding none of the neighbors can reproduce the pivot by preparing $`\tau_P`$, even if it holds other shares and is tested jointly with a reference.

Choose a set $`I`$ of pivots so that none belongs to any other selected pivot's neighborhood. Draw a physical survival mask. Hide a selected pivot's survival bit whenever its neighbors all survive or all are lost. An empty neighborhood always qualifies. The mask with these bits hidden is $`x`$. Complementing its visible bits gives $`\bar x`$. Neighbor bits are visible, so either orientation determines exactly which pivots are hidden. Write $`P(x)`$ for the coarse-mask probability.

For each pair $`x,\bar x`$ we can construct the two receiver channels jointly. Route all visible shares by the split the masks specify. Give each hidden pivot to the receiver holding all its neighbors, choosing either owner for an empty set. Each receiver samples the hidden bits for its own fine mask with their correct conditional Bernoulli law. The owner retains or discards the pivot as requested. The other receiver, if it needs that share, prepares $`\tau_P`$. Its marginal contains none of that pivot's neighbors. The product-state identity therefore applies even after selecting its other retained shares, and can be applied successively to multiple pivots. Restore vacuum on erased groups and the corresponding flags. Jointly classical extra records can be copied, then damped on each copy. Each receiver has exactly the marginal for its assigned coarse mask, including any fine-mask information available from the rails.

Define $`\alpha=\sum_x\min(P(x),P(\bar x))`$. Split off from each mask its probability mass $`\min(P(x),P(\bar x))`$. This gives a branch of total probability $`\alpha`$ on which complementary orientations are equally likely. Randomly exchanging the two receivers gives both the same channel on this branch. The residual branch is a normalized channel when it has positive mass. Branch probabilities are independent of the code input.

For a predetermined succession of codes, let $`\alpha_s`$ denote this mass in round $`s`$. One may use zero on unrestricted rounds. Conditional on a specified succession of branch types, split every current receiver on each symmetric branch and run its own copy of the controls. Positivity preserves the promised code support under conditioning, and full computational dephasing of the side records at each entrance preserves the native circuit and makes these records jointly classical on each conditioned trajectory. After $`h`$ splits there are $`2^h`$ equal receiver marginals. An $`N`$-receiver extension with identical qubit marginals has Bell fidelity at most $`1/2+1/(2N)`$ by the [Bell-projector norm bound](pure_damping_converses.md#6-one-layer-with-exactly-two-excitations). Averaging over branches gives

```math
 F_e\le\tfrac12\left[1+\prod_{s=1}^{D}(1-\alpha_s/2)\right],
 \qquad
 \sum_s\alpha_s\le-2\ln(1-2\epsilon)
 \quad\text{if the target is met}.
 \qquad\text{(RL3)}
```

## Complementary-mask probability

Use independent fair signs $`U_i`$ as an auxiliary probability space. A plus denotes survival. Let $`H`$ be the number of hidden pivot bits and $`S`$ the sum of visible signs. With $`b=1-p`$ and $`\lambda=\tfrac12\ln(b/p)`$, direct summation gives the exact identity

```math
 \alpha=q^r\,\mathbb E_{\rm fair}\exp(AH-\lambda|S|).
```

Indeed a coarse mask with $`u`$ visible plus signs and $`v`$ visible minus signs has probability $`b^u p^v`$, with the factors reversed for its complement. It has $`2^H`$ equiprobable fine completions under fair sampling, giving the formula.

To select pivots, join $`i`$ to each neighbor by an undirected edge. The graph has at most $`kr`$ edges and contains an independent set of size at least $`r/(2k+1)`$. For example, place vertices in uniformly random order and keep those earlier than all their neighbors. The expected number kept is $`\sum_i(1+\deg i)^{-1}\ge r/(1+2k)`$. Retain just $`s=\lfloor r/[4(k+1)]\rfloor`$ of them and put $`B=\bigcup_{i\in I}N_i`$. Now $`|B|+s\le r/4`$. Conditioning on the fair signs of $`B`$ determines $`H`$ and $`T=\sum_{j\in B}U_j`$. The remaining visible sum consists of $`M=r-|B|-H\ge3r/4`$ independent fair signs. Its probability of bringing $`S`$ within one of zero is at least

```math
 c_0 r^{-1/2}\exp(-C_0T^2/r).
```

Choose a parity-compatible integer nearest $`-T`$. Its binomial point mass has this lower bound by Stirling's inequalities, using $`|T|\le r/4`$ and the quadratic upper bound on binary relative entropy a fixed distance from the endpoints. Adjust $`c_0,C_0`$ for the finitely many small $`r`$. Jensen's inequality now gives

```math
 \alpha\ \ge\ c_p\,\frac{q^r}{\sqrt r}\,
     \exp(A\,\mathbb E H),\qquad
 \mathbb E H=\sum_{i\in I}\Pr_{\rm fair}(N_i\text{ is unanimous})
        \ge s\,2^{1-k}.
```

Here $`\mathbb E T^2=|B|\le r/4`$ absorbs the quadratic term into the constant. An empty neighborhood contributes one to the sum. Substitution in (RL3) proves (RL1). At the unrestricted sharp count $`Dq^r/\sqrt r=\Theta(\epsilon)`$, so the exponential factor must remain bounded, proving (RL2). The constants in the overlap bound are uniform in $`k`$.

## Stabilizer checks

Suppose the prescribed code is a binary stabilizer subspace encoding exactly one qubit, with $`m`$ internal qubits in each one-excitation group. Suppose a generating set has weight at most $`w`$, counting the groups each generator touches. There is no bound on how many checks can touch a group. If a group supports a nontrivial logical Pauli, its erasure kills the off-diagonal blocks between that Pauli's logical eigenspaces. These eigenspaces are one dimensional. Thus losing the group, of probability $`p`$, has an entanglement-breaking channel on the code and permits two equal receiver marginals even with classical side information.

Otherwise every group admits a local repair with $`k\le 2m(w-1)`$. Let $`W`$ be the binary symplectic projection of the stabilizer onto one group and let $`S_i`$ be the subgroup supported on that group alone, ignoring phases. The absence of a local logical gives $`W^\perp=S_i`$. An onsite Clifford makes the local stabilizers single $`Z`$'s on $`f`$ frozen qubits. On the remaining $`m-f`$ qubits the projected stabilizers cover every $`X,Z`$ pair. Choose at most $`2m`$ original checks spanning the projection. Products of them, cleaned using the onsite stabilizers, give single pivot $`X,Z`$'s with partners supported on their union of neighbors. Global commutation makes the neighbor partners symplectic pairs, with precisely the same commutation relations. A Clifford on the neighbors maps these partners to single-qubit $`X,Z`$'s. The pivot then consists of frozen qubits and halves of fixed Bell pairs with their other halves in the neighborhood. A repair can replace these pairs, restore the frozen qubits and undo the basis changes. There are at most $`2m(w-1)`$ neighbors in the union.

In a sequence of such codes, use the $`p`$-probability branch when a group carries a local logical, and the local repair bound otherwise. For sufficiently large $`r`$, $`p`$ also exceeds the lower bound needed in (RL1). At fixed $`m`$, additive-constant sharp excitation precision consequently requires

```math
 w\ \ge\ \frac{\log_2 r-\log_2\log_2 r-O(1)}{2m}
```

for a uniform upper bound on generating weights applying to a positive fraction of the rounds. The obstruction constrains codes returned to exact subspaces at the entrances. Global Clifford checks of growing weight can cost zero T gates in the project model. Whether a linear-width global construction can also use only $`O(r)`$ T gates per round at this excitation count remains open. The [global decoding construction](rail_processing.md) gives a nearly linear processing bound.

## Approximate repair

Suppose, as channels on each prescribed code, keeping a pivot together with its entire outside differs in half-diamond norm by at most $`\eta_i`$ from adjoining a fixed $`\tau_i`$ to the outside. Set $`\Delta=\sup_s\sum_{i\in I_s}\eta_i`$. On any one coarse branch the receiver simulation differs by at most $`\Delta`$, by discarding extra systems and replacing missing pivots one at a time. Use only the first symmetric branch. All earlier residual branches are the native ones and all later operations can be the full native channels on both simulated copies. A two-receiver qubit state has Bell fidelity at most $`3/4`$ on average. Thus

```math
 \epsilon\ \ge\ (\tfrac14-\Delta)\left[1-\prod_s(1-\alpha_s)\right]
 \qquad (\Delta\lt 1/4).
```

At target $`\epsilon\le\epsilon_0\lt 1/4-\Delta`$ this still implies $`\sum_s\alpha_s=O_{\epsilon_0,\Delta}(\epsilon)`$, so the same locality obstruction follows. For a code of dimension $`K`$, recovery of its normalized encoded Choi state with entanglement infidelity $`\delta_i`$ implies $`\eta_i\le K\sqrt{\delta_i}`$. To see this, purify the loss by retaining the old pivot and dilate the repair on the neighbors. Uhlmann's theorem compares the final pure state to the desired Choi state tensored with a pure state of the old pivot and repair environment. Tracing out the repair output and environment bounds the normalized Choi trace distance to a fixed pivot times the outside by $`\sqrt{\delta_i}`$. Conversion to half-diamond distance costs at most $`K`$. The fidelity premise tests the entire recovered code and its reference.

## Finite example

An exhaustive fair-mask check at $`p=1/8`$ matched the direct coarse-mask probabilities at $`r=5,7,9`$. At $`r=7`$ take pivots $`0,1,2`$ with neighborhoods $`\{3,4\},\{3,4,5\},\{4,5,6\}`$. The raw overlap $`3271/262144`$ increases to $`11687/524288`$ on 78 coarse masks. For a quantum check prepare Bell pairs $`(0,3),(1,4),(2,5),(6,R)`$ and apply CZ to $`(3,4),(4,5),(5,6)`$. Comparing the reference–receiver density matrices for all 128 masks gave exact agreement, including 25 nontrivial marginals with up to three simultaneous pivot replacements.
