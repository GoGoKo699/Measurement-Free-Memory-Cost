# Exactly 32 excitations for one million damping layers

At independent loss probability $`p=1/8`$, one unknown qubit can survive $`D=10^6`$ pure amplitude-damping layers with half-diamond error at most $`0.1`$ using **exactly 32 quantum excitations per layer**. Every protocol with a fixed count of 31 or fewer misses the target, even with unlimited site width and arbitrary ideal gap controls. The construction with the smallest rail pool below uses 2,048 rail sites, at most 4,096 total live qubits and at most 40,664 prescribed T or T† gates in each internal gap.

Each excitation's position can encode a quantum symbol. Width includes empty rail sites, work qubits and noisy classical records. The excitation count is across **all quantum data crossing a noise layer**. Additional records may cross a layer if jointly diagonal in their known basis, including their correlations with the data and reference. The model supplies fresh input-independent joint states and unrestricted initial and final channels. There are $`D-1`$ charged internal gaps. Write $`b=1-p`$, $`F_e`$ for the recovered Bell fidelity, and $`e_\diamond=\tfrac12\|\mathcal M-\mathrm{id}\|_\diamond`$. Testing on a Bell input gives $`e_\diamond\ge 1-F_e`$. [Noise and control model](thermal_model.md)

| Protocol | Quantum excitations | Rail sites | Live qubits, upper bound | T/T† per gap, upper bound | Half-diamond error |
|---|---:|---:|---:|---:|---:|
| Two-qubit cloner with protected estimate | 32 | 2,048 | 4,096 | 40,664 | $`<0.090901246`$ |
| Universal cloner with protected estimate | 32 | 8,192 | 10,000 | 119,000 | $`<0.086334345`$ |
| Odd threshold code | 33 | 2,112 | 4,096 | 44,779 | $`0.050648012443`$ to the shown precision |

These circuit budgets are upper bounds. The 32-excitation converse gives $`e_\diamond\ge0.0837849138701`$ to the shown precision. The exact minimum count also covers an entrance state diagonal in its total occupation sectors with a hard cap, since the protocol can read the sector without disturbance and pad it with independent excited spectators. Coherence between different total occupations requires a separate converse.

A circuit with a smaller width budget is available if the excitation count can increase. Using 73 excitations, concatenated dual rails meet the same target with at most 156 live qubits and 3,096 T/T-dagger gates per internal gap. [Matched finite comparison](compact_dual_rail.md)

## 1. Complementary counts bound the lifetime

For any fixed total $`r`$ let $`P_j=\binom rj b^jp^{r-j}`$. Define

```math
 C_r=\sum_{j\lt r/2}\sqrt{P_j^2-P_jP_{r-j}+P_{r-j}^2}
       +\mathbf1_{\{r\ {\rm even}\}} P_{r/2}/2,\qquad
 F_e\le\frac{1+C_r^D}{2}.
```

The sum starts at $`j=0`$. To see why two complementary receivers can be compared, represent an occupation basis state by its set $`x`$ of $`r`$ excited sites. Conditional on $`j`$ survivors, the normalized joint isometry to receiver and environment sends it to

```math
 \binom rj^{-1/2}\sum_{\substack{T\subseteq x\\|T|=j}}
       |T\rangle|x\setminus T\rangle .
```

Tracing the second output gives the native damping channel conditional on $`j`$. Tracing the first gives the native channel conditional on $`r-j`$. The count probability is independent of the input, even for a state entangled with a reference. Fix the unordered pair of counts in each layer. Split each current receiver according to that layer's pair and run the prescribed gap channel on each descendant. Copy known-basis classical records and apply their prescribed noise. If classicality holds for the averaged state, insert complete record dephasing at each entrance. This preserves that state and makes the conditional records copyable. Positivity also preserves the promised occupation support on components of the average. An even tie gives two equally weighted orientations. Thus all orientation histories occur as marginals of one joint state, with weights $`w`$ given by products of the respective conditional probabilities.

Let $`\Phi`$ denote the normalized Bell vector. Inserting $`\Phi`$ on the reference and receiver $`i`$, with identity on other outputs, defines an isometry $`A_i`$. For distinct receivers the overlap $`A_i^\dagger A_j`$ is a wire relabeling times $`1/2`$. The norm of the block Gram matrix of the maps $`\sqrt{w_i}A_i`$ is therefore bounded by the largest eigenvalue $`\lambda(w)`$ of

```math
 \tfrac12\bigl(\mathrm{diag}w+\sqrt w\sqrt w^{\,T}\bigr).
```

Consequently $`\sum_iw_iF_i\le\lambda(w)`$. For $`a=g(w)=2\lambda(w)-1`$, the rank-one eigenvalue equation gives $`\sum_iw_i/(1+a-w_i)=1`$. Under these summands as probabilities the random variable $`X=w_i`$ has mean $`a`$. Define $`Y=v_j`$ similarly for an independent weight vector $`v`$, with mean $`c=g(v)`$. The secular sum for the product weights at parameter $`ac`$ equals

```math
 \mathbb E\frac{(1+a-X)(1+c-Y)}{1+ac-XY}.
```

The fraction is separately concave on these supports. For fixed $`Y=y`$ its second derivative in $`X`$ has the sign of $`y[y(1+a)-(1+ac)]`$, which is nonpositive since $`y\le\lambda(v)=(1+c)/2`$ and $`(1+c)(1+a)\le2(1+ac)`$. The same argument holds for $`Y`$. Twice applying Jensen bounds the expectation by one. The secular sum is decreasing, hence $`g(w\otimes v)\le g(w)g(v)`$. Zero-weight histories may be omitted. For a two-way split $`g(x,1-x)=\sqrt{1-3x(1-x)}`$. Averaging its product over the independent unordered count pairs proves the bound.

At $`r=31`$ this gives $`F_e\le0.893941585276`$ to the shown precision. A rational certificate uses just $`j=14,15`$. For $`u=P_j,\ v=P_{31-j},\ z=3uv/(u+v)^2`$, the contribution to $`1-C_{31}`$ is $`(u+v)(1-\sqrt{1-z})\ge(u+v)(z/2+z^2/8)`$. Summing those two terms gives

```math
 1-C_{31}\ge
 \frac{186922688885298595869769801035}{806296770178766680198387053998637056}
 >0.23\,10^{-6}.
```

It follows that $`F_e\le(1+e^{-0.23})/2<0.9`$, since $`1+0.23+0.23^2/2>1.25`$. Independent excited spectators allow any smaller fixed count to be simulated at 31.

## 2. A polynomial code that recovers one qubit at a tie

Use $`F=\mathbb F_{64}=\mathbb F_2[t]/(t^6+t+1)`$ and $`K=\mathbb F_2`$. Label the polynomial basis by six-bit integers. The field trace $`\ell=\mathrm{Tr}_{F/K}`$ is the coefficient of $`t^5`$. Choose 31 ordinary evaluation points with labels 0 through 30 and one distinguished point with label 32. Their sum $`c`$ has trace one. Encode two binary symbols $`a,b'`$ as the uniform superposition of evaluation words for

```math
 f(X)=(a+b')X^{16}+(ca+h)X^{15}
             +\sum_{j=0}^{14}u_jX^j,\qquad
 h\in\ker\ell,\quad u_j\in F .
```

All masks in this expression are coherent. This binary linear code is prepared by Hadamards and a reversible binary linear transformation. Each field share is packed as one excitation in 64 sites. The same formulas hold for $`F=\mathbb F_{256}`$, $`K=\mathbb F_4`$, with the relative field trace, using 31 distinct trace-zero points and one trace-one point. This second choice carries two logical qubits in each symbol.

To recover, teleport through a freshly encoded Bell half and retain the transversal binary Bell outcomes at the surviving positions. A complete shift-label word is an evaluation of a polynomial $`q`$ of degree at most 16 with $`q_{16}\in K`$. A phase-label word has the same form after trace-dual basis conversion and multiplication of entry $`i`$ by $`P'(\alpha_i)`$, where $`P(X)=\prod_i(X-\alpha_i)`$. Indeed the coefficient of degree 31 in the remainder of $`fg`$ modulo $`P`$ gives

```math
 \sum_i f(\alpha_i)g(\alpha_i)/P'(\alpha_i)
  =f_{15}g_{16}+f_{16}g_{15}+c f_{16}g_{16}.
```

Taking the absolute trace shows that these phase words annihilate the zero logical coset. Their dimension over $`K`$ is $`16[F:K]+1`$, the full dimension of that annihilator. Substitution of the encoded coefficients gives the two logical labels, for both the shift word and the rescaled phase word,

```math
 \bigl(\ell(q_{15}),\,\ell(q_{15})+q_{16}\bigr).
```

At least 17 evaluations determine both labels. For exactly 16, subtract $`q_{16}\prod_{i\in S}(X-\alpha_i)`$ and interpolate the lower-degree polynomial on the survivors $`S`$. Its leading coefficient is $`U=q_{15}+x_Sq_{16}`$, with $`x_S=\sum_{i\in S}\alpha_i`$. As $`\ell(x_S)`$ is the distinguished-position indicator, $`\ell(U)`$ gives both Bell-frame components for the first symbol if that position is absent, or the second if present. Every full Bell read consistent with the surviving outcomes agrees on the available symbol's frame. This proves recovery on an arbitrary joint input, including one entangled with a reference. On a minority return $`I/2`$.

## 3. The compact memory and its protected endpoint estimate

First encode one qubit in the two binary symbols by the isometry $` |0\rangle\mapsto|00\rangle,\ |1\rangle\mapsto(|10\rangle+|01\rangle)/\sqrt2`$. A majority can invert it. On a tie either single-output channel is amplitude damping with survival parameter $`1/2`$. Write $`T=P_{16}`$, $`M=\sum_{j<16}P_j`$, using $`r=32`$.

In each gap the outgoing unary block and an input Bell port can be jointly reset to the fixed Choi state of the cloner followed by the code and rail packing. Binary Bell readout teleports the recovered qubit into this block with a known uniform input Pauli. At the next recovery correct the available binary output by its inverse. This implements a physical Pauli twirl of the whole logical channel, cancels the translation, and leaves its three Bloch factors equal to

```math
 h,\ h,\ k,\qquad h=1-M-T(1-1/\sqrt2),\quad k=1-M-T/2 .
```

At the initial endpoint apply a weak measurement of $`X`$ with Lüders effects $`(I\pm uX)/2`$. Save its sign and a sticky bit for the occurrence of a minority. On a minority history the final output is the saved $`X`$ eigenstate. Otherwise use the quantum output. Set $`H=h^D,\ J=k^D,\ z=1-(1-M)^D`$. The masks are independent of the instrument. With correct records the channel has diagonal factors $`H+zu,\ H\sqrt{1-u^2},\ J\sqrt{1-u^2}`$. The half-diamond error of a Pauli channel is one minus its identity probability, so the optimum strength for this endpoint protocol and its error are

```math
 u=\frac{z}{\sqrt{(H+J)^2+z^2}},\qquad
 e_{\rm ideal}=\frac{3-H-\sqrt{(H+J)^2+z^2}}4
              =0.0909012315778574\ldots .
```

Store each of the two Bell bits for its single wait and both endpoint records in 16-fold repetition. Each OR read mistakes a one with probability $`p^{16}`$ and reads a zero perfectly. Coupling to the ideal-record channel adds at most $`4Dp^{16}`$ in half-diamond distance, including the final reads. This yields the stated strict bound $`e_\diamond<0.090901246`$.

### Why the two-qubit tie score is optimal

Suppose the encoder is an isometry to two qubits. At a tie the decoder gets a uniformly chosen one, learns which one it got and may apply any local channel. The maximum mean Bell fidelity in this architecture is $`(3+2\sqrt2)/8`$. Each marginal of the economical isometry above attains this value. This is a one-tie optimum and leaves open the unrestricted finite-$`D`$ optimization.

For a Bloch map with linear part $`L`$, Bell fidelity is $`(1+\mathrm{tr}L)/4`$. A local decoder can be averaged with its spin-flip conjugate, with Kraus operators $`Y K_j^*Y`$, preserving its linear part and removing its translation. Every unital qubit channel is a mixture of unitaries, so an optimum uses a unitary on each side and those unitaries can be absorbed in the encoder. [Unital qubit channels](https://arxiv.org/abs/2301.01358)

The pure Choi vector $`\psi_{RAB}`$ has reference marginal $`I/2`$. With normalized Bell vector $`\Phi`$, the mean of its two Bell projection scores equals $`\tfrac12\max|\langle\psi|\eta\rangle|^2`$, over $`\eta=\Phi_{RA}x_B+\Phi_{RB}y_A`$ with $`\|x\|^2+\|y\|^2=1`$. Alignment of Schmidt vectors bounds this by $`(\mathrm{tr}G+2\sqrt{\det G})/8`$, where $`G=2\mathrm{tr}_{AB}|\eta\rangle\langle\eta|`$. For $`s=\langle x,y\rangle`$, contraction gives $`\mathrm{tr}G=2+2\mathrm{Re}s\le3`$ and $`\det G=1+2\mathrm{Re}s+|s|^2-\|x\|^2\|y\|^2\le2`$. Equality holds for $`x=y=|0\rangle/\sqrt2`$. If a reversible pre-encoding instrument supplies a classical flag, the exact correction criterion makes each nonzero refined Kraus operator proportional to an isometry. Revealing this refinement preserves the same upper bound. [Economical quantum cloning](https://doi.org/10.1103/PhysRevA.72.052322)

## 4. Circuit budgets and the higher-accuracy comparison

For the compact decoder, select the first 16 occupied groups as $`S`$ and the seventeenth as a one-hot indicator $`e`$, if it exists. A six-bit counter, two comparisons, two inclusion ANDs and a conditional increment at each position, plus final comparisons, cost at most $`32(6+12+2)+12=652`$ classical ANDs. For each $`i`$, form $`u_i=\prod_{j\in S,\ j\ne i}(\alpha_i-\alpha_j)^{-1}`$, using $`32\cdot31\cdot6=5,952`$ ANDs in total for mask-controlled fixed multiplications. Let $`d_i=e_i+\sum_{\ell\ne i} e_\ell/(\alpha_i-\alpha_\ell)`$, a binary linear function. The leading interpolation weights on $`S`$ are $`u_i`$ on its members. With an extra site they are $`u_i d_i`$ on $`S\cup e`$.

One six-bit product needs 18 ANDs. Split each operand into two triples. Three triple products suffice by Karatsuba. For each triple calculate its three diagonal products and three products of coordinate-pair sums, which give all symmetric cross terms by XOR. All assembly and modular reduction are binary linear. At each of 32 positions, use one such product for $`u_i d_i`$, twelve ANDs for the two scalar trace functionals of $`u_i`$ times the Bell words, twelve for the two scalar top-coefficient functionals of $`u_i d_i`$, and four for selections. Each scalar bilinear functional in six-bit arguments can use a fixed change of basis and six ANDs. Five more ANDs cover final frame adjustments and selection flags.

On each incoming group the in-place unary tree splits a prefix $`P`$ into its right child $`R=P d`$ and its left child $`P\oplus R`$ for next address bit $`d`$. The inverse reads the binary address and clears the unary wires at a cost of 63 clean-target ANDs per group. The outgoing Choi resource supplies the next unary block directly. Each clean-target AND or classical AND can use four T/T† gates. For controls $`a,b`$ and target $`c`$, one time-ordered realization is $`H_c,T_c,\mathrm{CNOT}_{b,c},T_c^\dagger,\mathrm{CNOT}_{a,c},T_c,\mathrm{CNOT}_{b,c},T_c^\dagger,H_c,S_c^\dagger`$. Its restriction to a clean target performs a coherent exact AND, and its inverse clears that image. On classical inputs its phases disappear.

Four 16-bit OR reads and the sticky update cost 61 classical ANDs. Reserve 32 T gates for the cloner and routing. Conditional CNOT costs seven, conditional controlled-$`H`$ costs nine by writing $`H=WZW^\dagger`$ for a Clifford conjugate of $`T`$, and two controlled swaps cost 14. This reservation includes two spare slots for cloner preparation. Thus the per-gap cap is

```math
 4\,[32\cdot63+652+5{,}952+32(18+12+12+4)+5+61]+32
 =40{,}664 .
```

Across 999,999 internal gaps this is 40,663,959,336 slots. The 4,096-qubit allocation comprises 2,048 rails, four binary banks of 192 slots each, 256 flags/counters and 1,024 further slots. The latter cover the 64 repetition wires, the cloner and sequential field arithmetic, for which 256 slots already suffice.

For higher accuracy, use the $`\mathbb F_{256}/\mathbb F_4`$ code above and a reversible universal cloner. Give one symbol to the first clone and the other to the second clone **and its machine**. One form of the cloner is $`(|\psi\rangle_A|\Phi\rangle_{Bx}+|\psi\rangle_B|\Phi\rangle_{Ax})/\sqrt3`$, where $`x`$ is the machine. Tracing the other registers gives either clone visibility $`2/3`$. The decoded majority can invert the isometry, and an exactly even split returns a universal clone. With $`V=(1-M-T/3)^D`$ the exact error without the weak estimate is $`3(1-V)/4=0.08643458644905\ldots`$.

For a counted inverse, one can equivalently prepare two Pauli flags $`x',z'`$ with amplitudes $`(3,1,1,1)/\sqrt{12}`$, then apply $`X^{x'} Z^{z'}`$ to the data. On the flag-only side, Hadamard on $`z'`$ followed by CNOT from $`z'`$ to $`x'`$ recovers the second clone on $`z'`$. The two flag-controlled Paulis are Clifford. On the majority branch their controlled inverses each take one Toffoli or Clifford conjugate. Fixed flag-basis conversion and two controlled swaps suffice for output selection.

Choose a uniformly random initial Pauli axis for the weak estimate and protect its axis, sign and minority flag in four classical repetition registers. Averaging the instrument gives visibility $`(1+2\sqrt{1-u^2})/3`$ on the retained input and $`u/3`$ on the recorded eigenstate guess. Optimizing gives visibility $`(V+\sqrt{4V^2+z^2})/3`$. Adding the same $`4Dp^{16}`$ record allowance gives $`e_\diamond<0.086334345`$. For the fixed circuit, select at most 17 survivors and interpolate their top two coefficients as above. The counts are 428 ANDs for selection, 8,192 for weights, 4,096 for their two products with the Bell words, 128 for two field products in second-coefficient recovery, and at most 200 for flags and frame routing. Both conversions cost $`2(8192-32)`$ clean ANDs. Add at most four unrestricted Toffolis and 61 classical ANDs for the records. The gate count is below 119,000 and the 8,192 rails, four banks of 256 binary slots, 128 flags, 500 work slots and 64 repetition wires fit below 10,000 live qubits.

For comparison, 33 groups over $`\mathbb F_{64}`$ can use the usual 17-of-33 polynomial code with secret constant coefficient. At most 16 losses give identity, and a higher loss count gives mixed replacement. If $`P=\Pr[\mathrm{Bin}(33,p)\ge17]`$, the exact error is $`3[1-(1-P)^D]/4`$. The outgoing unary Choi resource teleports directly into the code. Store its two Pauli bits as $`Z`$ signs of two unused logical $`|+\rangle`$ qubits in the same field symbol. The logical signs factor over the shares by full-set interpolation. On unary sites these are controlled physical $`Z`$'s and cost only Cliffords. A successful read recovers the signs and corrects the Pauli. On failure return $`I/2`$. One incoming tree uses $`33\cdot63=2,079`$ clean ANDs. Two degree-16 words are decoded by survivor Lagrange weights at zero, using $`33\cdot32\cdot6=6,336`$ classical ANDs for controlled constant field products, $`33(2\cdot6^2+6)=2,574`$ for masking and both word products, and $`34\cdot6=204`$ for counting. Add one unrestricted controlled swap. This gives $`4(2,079+6,336+2,574+204)+7=44,779`$ T gates per gap.

The verifier computes rigorous dyadic enclosures for the finite error ceilings, checks the rational exclusion of 31, and exercises the two finite-field decoders and circuit identities. Run `python3 verification/thermal/rail_benchmark.py` from the repository root. [Finite benchmark verifier](../verification/thermal/rail_benchmark.py)
