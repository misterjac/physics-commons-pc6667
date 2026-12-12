# Waterbag production and a geometric test for incomplete relaxation

## Dynamics and what is needed for closure

Take periodic position and unbounded one-dimensional velocity, with sufficiently decaying smooth f. Brackets mean the spatial average combined with velocity integration unless an x subscript restricts them to position. Work in a fixed zero-total-momentum frame. Incompressible Vlasov transport can include the full self-consistent Poisson field. For each species let
`ρ(η)=⟨δ(f−η)⟩`, `L(η)=⟨1_{f>η}⟩`, and `A(η)=⟨(f−η)₊⟩`. Thus L=−A′ and ρ=A″. All formulas for η are on positive levels.

For weak smoothing ∂v(D ∂v f) with D≥0, define the level-conditioned dissipation density Q(η,t)=⟨δ(f−η)D|∂v f|²⟩. For any smooth test χ supported at positive levels the exact identity d⟨χ(f)⟩/dt=−∫χ″(η)Q(η)dη follows by integration by parts. Hence ∂tρ=−∂η²Q and ∂tA=−Q. This is a dissipation balance in level space. Substituting a constant unconditioned diffusivity for Q/ρ is unwarranted. The sign and the conditional input are familiar from scalar-PDF methods. Density is conserved for vanishing velocity boundary flux. Pure velocity diffusion can inject kinetic energy and should only be used as an isolated-plasma proxy when that drift is bounded separately.

For an exactly energy-conserving weak mechanism choose the one-species Dougherty collision term at each position,
`C[f]=ν ∂v[(v−U)f+θ∂v f]`,
where U=∫vf/∫f, θ=∫(v−U)²f/∫f and ν is positive, constant for that species. It preserves local density, momentum and kinetic energy by integration by parts. Summed mobile kinetic plus self-consistent electrostatic field energy is conserved. Now D=νθ. The drift adds ν⟨fχ′(f)−χ(f)⟩. Taking χ=(f−η)₊ gives
`(∂t+νη∂η) A = −Q`.
The corresponding law for ρ is its second η derivative. Specifically,
`∂tρ = −ν[2ρ+η∂ηρ]−∂η²Q`.
The initial condition and the dissipative history give a reconstruction without differencing histograms in time:
`A(η,t)=A(η exp(−νt),0)−∫₀ᵗ Q(η exp(−ν(t−s)),s)ds`.
This identity holds weakly across critical levels. A direct kinetic simulation can histogram the nonnegative weights D|∂v f|², or independent time pairs can test the reconstructed stop-loss function A. Smooth a field at a specified resolution before evaluating squared gradients and check convergence. PIC noise need not realize a Dougherty operator.

There is no general autonomous law based solely on ρ and total energy. On periodic x take f_k=g(v)[1+a cos(x+kv)], 0<a<1. Use g(v) proportional to (sin(v)/v)⁸, defined continuously at zero. Its Fourier transform is supported on [−8,8], and its first two velocity moments are finite. For any k>8 all spatial profiles of density, first moment and second moment are constant, since the transform and its first two derivatives vanish there. The zero electric field is a consistent initial field. Averaging over x makes ρ, A and the total energy independent of k. Yet
`⟨|∂v f_k|²⟩=(1+a²/2)∫g′²+(a²k²/2)∫g²`.
The time derivative of ⟨f²⟩ is ν⟨f²⟩−2νθ⟨|∂v f|²⟩ at that instant. Two such states must have different initial waterbag histories. Conditional gradient information is a physical dependency.

## Activation of the Gardner ground energy

Restack each superlevel set into a spatially uniform interval |v|<L(η)/2. Layer integration gives E_G=(m/24)∫ L³ dη per unit spatial volume. The formula is one-dimensional in v.

### Ordinary production density on regular time intervals

Here are sufficient hypotheses. Assume the stop-loss balance above, finite mass and second moment, and for almost every time locally absolutely continuous L and Q in positive level, with ρ=−∂ηL a function. Assume L³ is absolutely continuous in time as an L¹(dη) function with derivative 3L²∂tL, that ∂tL=ν(ηρ−L)+∂ηQ holds almost everywhere, and that L²|∂ηQ|, LρQ and ηL²ρ are integrable in level and locally in time. Require L²Q and ηL³ to vanish at both level endpoints. Integrable singularities at critical levels are allowed when these hypotheses hold. Integrating the two derivatives by parts gives ∫ηL²ρ=∫L³/3 and ∫L²∂ηQ=2∫LρQ. Consequently

    dE_G/dt + 2νE_G = P(t),       P(t) = (m/4)∫ LρQ dη.

For drift-free diffusion set the drift coefficient ν to zero while retaining its prescribed D in Q. A quadratic Casimir decay measures ∫Q and loses the Lρ weighting. A finite-width top hat has a jump in L at its height. The ordinary density formula above is applied only on intervals satisfying the stated hypotheses.

### Weak balance including finite-width top hats

Use the comoving level y=η exp(−νt), B_t(y)=A(exp(νt)y,t), F_t(y)=−∂yB_t=exp(νt)L(exp(νt)y,t). Then (m/24)∫F_t³dy=exp(2νt)E_G(t). For s<t put

    D_st(y) = B_s(y) − B_t(y),
    S_st(y) = F_t(y)² + F_t(y)F_s(y) + F_s(y)².

For mass-preserving finite-energy data, B is continuous down to zero and locally absolutely continuous at positive levels. Each F is decreasing and belongs to L³. Indeed each velocity layer of length l costs at least l³/12 in second moment, and Jensen applies to the spatial average. Since ∂yD_st=F_t−F_s, the exact finite-interval law is

    exp(2νt)E_G(t) − exp(2νs)E_G(s) = (m/24) ∫ D_st(y) (−dS_st(y)).

To prove it, factor the difference of the cubes and integrate by parts in the Lebesgue–Stieltjes sense. At infinity S tends to zero and D is bounded. At zero equal mass gives D_st(0)=0. Hölder gives |D_st(y)|≤y^(2/3)‖F_t−F_s‖_{L³(0,y)} and monotonicity gives yF_i(y)³≤∫₀ʸ F_i³ for i=s,t. Thus D_st S_st vanishes there too. At any jump y₀ the contribution inside the integral is exactly D_st(y₀)[S_st(y₀−)−S_st(y₀+)]. This prescription also covers coincident jumps and any continuous singular part. It avoids choosing a value for a discontinuous L times an atom of ρ.

When the kinetic stop-loss equation holds distributionally on positive times with time traces, D_st is the time integral of Q(exp(νr)y,r) from s to t, as a distribution in y. Use its continuous representative fixed by B_s−B_t at atoms. For s>0 this follows directly by changing variables in the weak equation. Nonnegative Q makes D_st≥0. Given the dissipation history one can recover B_t and its derivative from B_s before evaluating the formula. Equivalently, exp(2νt)E_G(t) is nondecreasing and its distributional derivative defines a positive production measure. On regular intervals this measure has density exp(2νt)P(t).

### Initial limit and diagnostic

Assume a strong initial trace in spatially averaged L¹((1+v²)dv). For the symmetric difference of the two superlevel sets the same interval lower bound and Jensen give

    ∫ |L_t−L_0|³ dη ≤ 12 ⟨v² |f(t)−f(0)|⟩.

This follows by bounding the absolute difference of the volumes by the volume of the symmetric difference and integrating its indicator in η. Thus F_t→F_0 in L³ by continuity of dilation, E_G(t)→E_G(0), and B_t→B_0 uniformly by the L¹ contraction of the positive part and continuity of dilation of A_0. Taking s down to zero in the finite-interval identity now gives exactly the formula with F_0, including its jumps. The integrated dissipation has the stated continuous representative in this limit. No instantaneous gradient square of a top hat is needed.

In particular two disjoint beams of height H and individual width w give L_0=2w on (0,H) and zero above, hence E_G(0)=mH(2w)³/24. For a homogeneous symmetric pair under the Dougherty operator the initial trace follows explicitly. Its evolution is the law of exp(−νt)V₀ plus independent centered Gaussian noise of variance θ(1−exp(−2νt)), multiplied by the conserved mass, where θ is the original velocity variance. Dilation and Gaussian convolution converge in weighted L¹ for this bounded compactly supported initial density (translation is continuous there and Gaussian second moments vanish). For an inhomogeneous kinetic solution the trace and stop-loss balance are hypotheses to check. The image analysis below uses only the instantaneous geometric identity. It assumes no such trace or collision model for PIC data.

For each species write dM_s for the production measure above. Its reconstructed ground energy is H_s(t)=exp(−2ν_s t)[E_G,s(0)+∫_(0,t] dM_s]. On regular intervals this is exactly the exponential convolution of P_s with the damped initial energy. The fractional gap is at least δ exactly when ΣH_s≤(1−δ)E_tot, and at most ε when ΣH_s≥(1−ε)E_tot. With energy drift use measured final E_tot or propagate its uncertainty. Cold ideal delta beams require a specified resolution or regularization. A starting histogram alone does not determine the subsequent dissipation.

## A diagnostic without taking noisy gradients

There is a second, local description using a single snapshot. At threshold η let S_x={v:f(x,v)>η}, with length l, centroid c and central second moment I=∫_{S_x}(v−c)²dv. Give empty layers zero contribution. At fixed length the centered interval minimizes second moment, so I≥l³/12. Writing L=⟨l⟩_x gives an exact decomposition per species:
```
E_kin − E_G = (m/24) ∫ ⟨(l−L)²(l+2L)⟩_x dη
             + (m/2) ∫ ⟨l c²⟩_x dη
             + (m/2) ∫ ⟨I−l³/12⟩_x dη.
```
The three terms measure spatial variation in layer width, directed layer motion, and the kinetic cost of gaps in velocity layers relative to centered intervals at their own centroid. Add the field energy once after summing species. Each term is nonnegative. At any observation time, a persistent term that exceeds a finite fraction of E_tot certifies incomplete relaxation. If all three and the field energy vanish relative to E_tot, the fractional gap vanishes; small values give a quantitative upper bound. Equality at zero implies a centered, spatially uniform monotone rearrangement up to null sets. The criterion requires more information than the initial particle masses or the linear two-stream growth rate.

Two simpler lower bounds follow by Jensen and Cauchy–Schwarz. If M=sup f is finite, n(x)=∫f, j(x)=∫v f, then the first term is at least m⟨|n−⟨n⟩_x|³⟩_x/(24M²) and the second is at least m⟨j²/n⟩_x/2. For the first use |l−L|³≤(l−L)²(l+2L) and integrate over an interval of length M. The stronger layer diagnostic also detects counterstreaming with very small net flow.

## Matched benchmarks from Ewart et al.

We evaluated the three terms on **each of the six published phase-space images** in arXiv:2409.01742. These are normalized snapshots of electron distributions. The pair distributions are statistically charge symmetric in this benchmark. Read each image using its own figure's nonlinear grayscale palette, integrate exact uniform velocity-cell moments, and resolve all displayed intensity thresholds. The original paper's ground-to-total energy histories were read independently from the vector paths in its comparative plot. [Reproduction code](figure.py) · [Results at two spatial/velocity strides](figure_output.csv) · [Original paper](https://arxiv.org/abs/2409.01742)

| Plasma and time in inverse electron plasma frequency | Width / kinetic | Centroid / kinetic | Shape / kinetic | Image gap / kinetic | Authors’ gap / total |
|---|---:|---:|---:|---:|---:|
| Electron only, 500 | 0.0414 | 0.0144 | 0.2730 | 0.3288 | 0.3681 |
| Pair, 500 | 0.0035 | 0.0047 | 0.0571 | 0.0652 | 0.0673 |
| Electron only, 2500 | 0.0614 | 0.0043 | 0.2068 | 0.2725 | 0.2991 |
| Pair, 2500 | 0.0007 | 0.0020 | 0.0120 | 0.0146 | 0.0174 |

The two plasmas already separate by time 500. In the late electron snapshot the holes leave a large unfilled-interval cost and measurable spatial width variations. Net layer translation accounts for less than half a percent of the displayed kinetic energy. In the pair snapshot all three deficits are small. This attributes the residual gap to specific geometry and tests it against a different published diagnostic. It does not derive nonlinear hole survival from equal linear growth rates.

The three reported stop-loss moments at fixed levels 0.1, 0.2 and 0.4 decrease across the three snapshots for both plasmas (one becomes zero at reported precision). The scale here normalizes particle density in the displayed velocity window to one, with v in beam-speed units. These changes are consistent with erosion of high levels. A specific collision frequency or an instantaneous conditional-gradient history cannot be recovered from these snapshots alone. The plots cover |v|≤4v_b, use 8-bit intensities, omit the electrostatic field and each have its own amplitude normalization. The authors also use the smaller electron-only computation for the phase-space snapshots and the larger convergence run for the energy-ratio plot. Consequently the image and original ratios have different denominators, and the electron comparison is across two simulation runs. Stride sensitivity checks sampling, not unresolved tails, color quantization or particle noise. No raw-data reproduction or fitted PIC collision operator is claimed.

## Sources

Gardner introduced the collisionless restacking bound. The smoothing and scalar-PDF ingredients have independent precedents. Ewart et al. identified the two plasma outcomes, the role of electron holes, and the evolution of the Casimirs. Nastac et al. describe the turbulent cascade of the quadratic Casimir. Our result combines a level-resolved evolution and energy balance with a positive spatial, flow and shape decomposition and its measurement on both published benchmarks. [Gardner](https://doi.org/10.1063/1.1706823) · [Dougherty](https://doi.org/10.1063/1.2746779) · [Pope](https://tcg.mae.cornell.edu/pubs/Pope_PECS_85.pdf) · [Ewart et al.](https://arxiv.org/abs/2409.01742) · [Nastac et al.](https://arxiv.org/abs/2503.17278)
