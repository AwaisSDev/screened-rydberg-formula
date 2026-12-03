# A screened Rydberg formula for successive ionization energies of atoms and atomic ions

**Muhammad Awais**

Independent researcher, Multan, Pakistan. Correspondence: mawais9171@gmail.com



---

We calculate successive ionization energies of atoms and atomic ions using a screened Rydberg formula. The inputs are the nuclear charge and electron configuration. We take the first-order screening coefficient from the nonrelativistic 1/Z expansion and fit a correction to the effective charge. Bounding that correction leaves the leading two terms of the nonrelativistic expansion unchanged for the supplied coefficient. The fit has 33 shared parameters. On the 5,847 fitted NIST values, the mean absolute percentage error (MAPE) is 1.87 % and the median absolute percentage error is 0.94 %.

With the fit restricted to Z ≤ 54, the error on 4,362 values for Z = 55–110 is 6.60 %, compared with 11.6 % for Slater's rules. Heavy-element data informed the model's design and selection. On the 54 heavy neutral atoms, the 33-parameter formula gives 21.8 % MAPE and predicts a negative first ionization energy for Lr. The 8-parameter pocket formula gives 12.3 % on those atoms.

---

## I. INTRODUCTION

The nonrelativistic Bohr energy Ry Z²/n² gives the ionization energy (IE) of a one-electron ion. With more than one electron, the ionization energy also depends on the repulsion among electrons. We test how well a single screened charge describes successive ionization stages.

Slater [1] estimated the effective charge Z − σ by assigning screening weights to electrons in different shells. Clementi and Raimondi [2], [3] obtained screening constants from optimized self-consistent-field orbital exponents. Both methods were developed for orbitals of neutral atoms. Applied to the NIST rows here by taking differences of total energies, they give mean absolute percentage errors of 11.8 % and 120 %, respectively (Sec. IV).

At large Z, the first correction to the hydrogenic energy can be calculated by perturbation theory. Layzer [4], [5] writes the nonrelativistic energy as E = Z²E₀ + ZE₁ + E₂ + …. Hydrogenic Slater integrals supply the first-order matrix elements. If degenerate configurations mix, E₁ is the eigenvalue for the state in question. The first-order ionization coefficient then fixes the large-Z screening constant. Higher orders have been calculated for two-electron ions [6], [7]. Edlén [8] describes the observed regularities along isoelectronic sequences. Screening theory combined with many-body perturbation theory has also been used for transition energies of highly charged ions [9].

Plasma models have used screened hydrogenic orbitals since the work of Mayer [10] and More [11]. Later calculations accounted for orbital splitting [12], [13], used analytical potentials [14], [15], fitted relativistic subshell constants [16], or computed the screening self-consistently [17]–[21]. The need for atomic data across many charge states also arises in average-atom models [22] and in kinetics and radiation-hydrodynamics codes [23], [24]. SpK is one example that uses screened hydrogenic atoms [24].

Numerical alternatives include Hartree–Fock and Kohn–Sham density functional methods [25–27], correlated nonrelativistic energies [28], and Dirac–Fock calculations for ions with 3 to 105 electrons and Z up to 118 [29]. Our formula keeps the first-order screening coefficient and constrains the fitted correction to the effective charge. The fitted parameters are shared across isoelectronic sequences.

We test the formula on 5,847 successive ionization energies from NIST and repeat the comparison after restricting the fit to elements through Xe. The comparison with Kregar and Di Rocco covers all 5,847 rows, subject to the valence discrepancies discussed in Sec. IV E. The comparison with the published constants of Mendoza et al. covers 5,011 rows.

---

## II. THEORY

Sec. II A uses atomic units; energies are converted to eV with Ry = 13.6057 eV. Z is the nuclear charge, N the
number of electrons before ionization, and Z_a = Z − N + 1 the charge seen by the departing electron. (n, l) is the
removed subshell and k its occupancy.

### A. First-order screening from the 1/Z expansion

Scaling r → ρ/Z turns the non-relativistic Hamiltonian into H = Z²[H₀ + Z⁻¹V], with H₀ hydrogenic and
V = Σ 1/ρ_ij. Rayleigh–Schrödinger perturbation theory in 1/Z then gives, for a fixed configuration and term,
E(Z, N) = Z²E₀ + ZE₁ + E₂ + …, and the ionization energy is

$$\mathrm{IE}(Z,N)=Z^2\Delta E_0+Z\,\Delta E_1+\Delta E_2+\dots,\qquad \Delta E_k=E_k(N-1)-E_k(N). \tag{1}$$

At zeroth order ΔE₀ = 1/(2n²). At first order we form the matrix of V in the relevant Z = 1 hydrogenic space. The radial integrals F^k and G^k are rational because the products of radial functions are polynomials times exponentials with rational decay constants. Examples are F⁰(1s,1s) = 5/8, F⁰(1s,2s) = 17/81 and G⁰(1s,2s) = 16/729. We evaluate the integrals in rational arithmetic and combine them with the angular factors. For a single open subshell we project onto the Hund term. Where we include degenerate configuration mixing, we diagonalise V within the retained Layzer complex. The resulting eigenvalues can be irrational. When either configuration in the ionization pair has two or more open subshells, we use an approximate high-spin coupling scheme. This affects 284 of the 5,847 rows.

Completing the square in the first two terms defines the first-order screening constant

$$\mathrm{IE}\simeq \Delta E_0\,(Z-\sigma_1)^2,\qquad \sigma_1=-\frac{\Delta E_1}{2\Delta E_0}=-n^2\Delta E_1 . \tag{2}$$

The coefficient σ₁ is the large-Z screening constant for the chosen nonrelativistic states. It introduces no fitted parameter. For He-like ions E₁(1s²) = 5/8, giving σ₁ = 0.6250. For Li-like ions E₁(1s²2s) = 5965/5832 = 1.0228052, giving σ₁ = 1.5912. For Be-like ions the lower eigenvalue of the retained 1s²2s² and 1s²2p² singlet complex is (2813231 − 5√1509308377)/1679616 = 1.5592742084. This gives σ₁ = 2.145876. The single-configuration energy 586373/373248 would instead give σ₁ = 2.192783.

Near neutrality, the residual charge Z − σ is small, so a screening error can produce a much larger relative error in the ionization energy. The completed square also imposes a constant term ΔE₁²/(4ΔE₀) that is 24–26 % above the second-order result for He- and Li-like ions. We fit the remainder in Sec. II B to account for terms beyond first order.

### B. The screened Rydberg form with a bounded remainder

The final model is

$$
\begin{aligned}
\mathrm{IE}(Z,N)&=\mu(Z)\Big\{\mathrm{Ry}\,\frac{Z_\mathrm{eff}^2}{n^2}\,F_{n,j}(Z_\mathrm{eff})\Big[1+r_c\,\frac{(Z\alpha)^2}{n}\Big(\frac{Z_\mathrm{eff}}{Z_a}-1\Big)\Big]+\mathrm{Ry}\,\frac{x_l\,K_l(k)}{n^2}\Big\}\\
&\quad-\big[\Delta E_\mathrm{QED}+\Delta E_\mathrm{FNS}\big]_{Z,n}\Big(\frac{Z_\mathrm{eff}}{Z}\Big)^2,
\end{aligned} \tag{3}
$$

where the last term applies only to the removal of an ns electron with n ≤ 2, and

$$
\begin{aligned}
Z_\mathrm{eff}&=Z-\sigma_1(\mathcal C)-D,\qquad
D=\frac{T}{Z_a+\kappa+|T|/h},\\
h&=\begin{cases}(N-1)-\sigma_1 & T\ge 0\\ \sigma_1 & T<0\end{cases},\qquad
T=\sum_{g}\tau_g\,\nu_g+\sum_{c}\delta\tau_c\,\nu_c .\end{aligned} \tag{4}
$$

Each of the other N − 1 electrons, in a subshell (n′, l′), is counted in exactly one of five screening groups ν_g.
The group *same* holds the k − 1 other electrons of (n, l). The group *out* holds outer electrons, with n′ > n or with
n′ = n and l′ > l. All remaining electrons are inner. For an s or p target, inner electrons with n′ ≥ n − 1 form *in*
(the ns electrons of an np target plus the whole (n − 1) shell, including its d and f electrons) and those with
n′ ≤ n − 2 form *core*. For a d or f target, every inner electron, from the same-n lower-l subshells down to 1s, is
in *df*. Hence Σ_g ν_g = N − 1, and each group has a coefficient τ_g. As (ν_same, ν_in, ν_core, ν_df, ν_out), O 2p⁴
gives (3, 4, 0, 0, 0) and Na 3s gives (0, 8, 2, 0, 0). Fe 3d⁶4s² with 4s removed gives (1, 14, 10, 0, 0), because 3d⁶
belongs to the (n − 1) shell. Pb 6p² gives (1, 20, 60, 0, 0), with 6s²5s²5p⁶5d¹⁰ in *in* and every electron with
n′ ≤ 4, including 4f¹⁴, in *core*.

The screening classes ν_c (Table IX) refine the groups. An electron's class depends on the target type (s/p, d or
f), on n − n′ and on l′. Each class lies inside one group, and an electron of class c in group g contributes
τ_g + δτ_c to T. The penalty in Sec. III A shrinks the deviations toward their group values. Two of the 21
classes are empty in all 5847 rows and carry no δτ_c: sn_out (n′ = n, l′ > l) and out_sp (n′ > n, s/p target). That
leaves the 19 listed in Table IX. The bounded 9-parameter variant and the pocket formula (Appendix A) use the
five groups without classes. An independent implementation of the rule reproduces the code's group and class counts
with 0 mismatches on all 5847 rows and on all 7,021 configurations with Z ≤ 118.

The removed subshell (n, l) is the one whose occupancy drops from the N-electron configuration to the NIST ground
configuration of the (N − 1)-electron ion. The N-electron configuration is the NIST ground configuration, or the
Madelung order if the ion is not tabulated. For a rearranging ion (e.g. V 3d³4s² → V⁺ 3d⁴) it is the subshell that
loses most electrons, with ties going to larger n and then larger l. If the (N − 1)-electron ion is not tabulated,
or the user supplies the configuration, the outermost subshell (largest n, then largest l) is removed.

The Hund term uses K_l(k) = [P(k) − P(k−1)] − 2l(k−1)/(4l+1), the change in the number of parallel-spin pairs
relative to a statistical average. P(k) is the number of parallel-spin pairs of l^k under Hund's first rule.
Equivalently K_l(k) = (2l+1)(k−1)/(4l+1) for k ≤ 2l+1 and K_l(k) = −K_l(4l+3−k) above half filling, so K_s ≡ 0,
K_p = 0, 0.6, 1.2, −1.2, −0.6, 0 for k = 1…6, K_d = (5/9)(0, 1, 2, 3, 4, −4, −3, −2, −1, 0) and
K_f = (7/13)(0, 1, …, 6, −6, …, −1, 0). The amplitude x_l is fitted for l = p, d, f; s electrons have no Hund term.

Three inputs need a precise definition. σ₁ is evaluated for the *frozen* configuration, the N-electron configuration
minus one (n, l) electron, and not for the ground configuration of the ion. The two differ only for the 63
rearranged rows, and the choice keeps ΔE₀ = 1/(2n²) on those rows. The reduced-mass factor is μ(Z) = M/(M + m_e),
where M is the nuclear mass of the isotope used in the QED tabulation [30]. The QED and finite-nuclear-size shift is
applied only to 1s and 2s removal (427 rows); it is the one-electron shift of Sec. II D for charge Z, scaled by
(Z_eff/Z)², and reaches at most 0.9 % of the IE (at Z = 110, N = 2). For N = 1, T = 0 and so D = 0.

A reader cannot reconstruct the frozen-configuration σ₁, μ(Z) or the QED/FNS shift from the text alone, so we publish
every per-row input as a table in the repository: removed subshell, k, j, σ₁, ν_g, ν_c, K, μ and QED/FNS. A short
script that uses only this table, the equations above and the parameters of Table VIII (it imports no model code) reproduces the production code on all 5847 rows to 7·10⁻¹⁶ relative, for the final model and for the bounded 9-parameter variant.

For κ > 0, Zₐ ≥ 1 and 0 ≤ σ₁ ≤ N − 1, Eq. (4) gives Zₐ ≤ Z_eff ≤ Z. For h > 0 we can write D = sign(T)·h·u/(1+u), with u = |T|/[h(Zₐ+κ)]. Thus |D| < h for finite nonzero T. The continuous limit at h = 0 is D = 0. We checked the condition on σ₁ for the 7,021 ground and Madelung configurations used at Z ≤ 118. The code warns if a supplied configuration falls outside that condition.

At fixed N and fixed configuration, D = O(1/Z). The nonrelativistic screened Rydberg term therefore expands as Ry[Z² − 2Zσ₁ + O(1)]/n². The fitted screening correction first enters at order Z⁰. The coefficients of Z² and Z agree with the nonrelativistic series where the chosen states and first-order calculation give the corresponding ΔE₀ and ΔE₁. This statement applies to the screened nonrelativistic term of Eq. (3).

### C. Charge-dependent penetration along isoelectronic sequences

We found the remainder's dependence on 1/(Z_a + κ) empirically. Along every isoelectronic
sequence the excess charge p = Z_eff − Z_a grows with ion charge q as p∞ − τ/(Z_a + κ), with one κ for all
sequences. For the Na sequence (3s), p = 0.84, 1.15, 1.34, 1.46, 1.56 for q = 0–4 and 2.11 at q = 20. Adding the term
reduced the error of the purely fitted model from about 9 % to about 2 % MAPE. This is an independent rediscovery of
the kind of smooth isoelectronic regularity that atomic spectroscopy uses routinely [8], and it is consistent with Layzer's theory, in which the
screening constant is σ₀ + σ₁′/Z + …. What is specific here is narrower: one denominator for all sequences, combined
with first-order σ₁ and the saturation bound of Sec. II B.

### D. Relativistic, recoil, finite-size and QED corrections

F_{n,j}(ζ) is the exact ratio of the point-nucleus Dirac binding energy to the Schrödinger energy for charge ζ. With
x = ζα and κ = j + ½, F = (2n²/x²)·{1 − [1 + (x/(n − κ + √(κ² − x²)))²]^(−1/2)}. j follows jj filling, l − ½ while
k ≤ 2l and l + ½ otherwise. We write F to avoid confusion with the screening remainder D.

The bracket 1 + r_c(Zα)²(Z_eff/Z_a − 1)/n is a Fermi–Segrè-type correction for the penetration of the valence
electron into the region of full nuclear charge. Its five coefficients r_c, for the classes s, p½, p3/2, d and f,
are fitted.

For one-electron ions we use the Dirac energy with a numerically solved finite-nuclear-size (FNS) shift,
Barker–Glover recoil, the Uehling vacuum polarisation computed over the Dirac 1s density, and the one-loop self-energy
function F_SE(Zα) from the all-order tabulation of Yerokhin and Shabaev [30]. The 2 × 110 tabulated values are
external theory inputs, not fitted parameters. In the many-electron formula the QED and FNS shifts are applied only to
1s and 2s removal, scaled by (Z_eff/Z)². The closed-form low-order Zα expansion of F_SE cannot replace the table: it
matches the table at Z = 1 but diverges for Z ≳ 15, and it gives 0.354 % MAPE on H-like ions, worse than no QED.

### E. Density functional theory as a physics check

We also wrote a radial Kohn–Sham LSDA solver (Slater exchange plus VWN5 correlation). It reproduces the NIST LDA
reference total energies [27] to about 10⁻⁶ hartree (e.g. Ne −128.233481). That reference uses the same functional,
so the agreement verifies the implementation, not the physics. ΔSCF ionization energies from this solver have no
fitted parameters and serve as an independent check that is not a formula (Sec. IV B). DFT does not enter the formula.

### F. Parameter count

The final model has 33 fitted global parameters:

| block | count |
|---|---|
| group screening τ_g | 5 |
| saturation denominator κ | 1 |
| class deviations δτ_c (ridge-shrunk; counted in full) | 19 |
| relativistic penetration r_c | 5 |
| Hund amplitudes x_l (p, d, f) | 3 |

There are no per-element or per-ion parameters, and the prediction code never reads a NIST ionization energy. The
fitted values are in Table VIII (Appendix) ; the class definitions and their fitted deviations δτ_c are in Table IX.

Each model name in this paper refers to one model:

| name | params | definition |
|---|---|---|
| **Screened Rydberg formula** (final) | 33 | Eq. (3) with groups, classes, relativistic bracket |
| **bounded 9-parameter variant**  | 9 | Eq. (3) with the five groups only (no δτ_c) and no relativistic bracket (R = 1) |
| **pocket formula**  | 8 | Appendix A. No σ₁, no bound: Z_eff = Z − Σ s_g ν_g − t(N−1)/(Z_a+κ) |

The bounded 9-parameter variant uses the pocket formula's five electron groups but is a different model.

---

## III. DATA AND VALIDATION PROTOCOL

### A. Data

The reference data are the 5847 successive ionization energies of the NIST Atomic Spectra Database [31] for
Z = 1–110, all charge states, with NIST ground configurations. We took them from ASD version
5.12 [31], the current version at the time, on or before 5 October 2026; the project log records results computed
from these data on that date, and the original download timestamp was not kept. The database flags 311 values as
experimental, 919 as semi-empirical and 4617 as theoretical. Every metric below uses all 5847 rows unless stated
otherwise. By status, the final model's all-data fit gives 4.63 % MAPE on experimental rows (median 2.86 %,
n = 311), 2.20 % on semi-empirical rows (median 0.83 %, n = 919) and 1.62 % on theoretical rows (median 0.92 %,
n = 4617). The experimental rows are mostly neutral atoms and low-charge ions (98
neutral, 193 of 311 with charge ≤ 2, median charge 2), the hardest regime for the formula, so their higher error
reflects the neutral-atom weakness rather than a disagreement with experiment.

Three subsets recur below: the 108 neutral-atom first IEs, the 110 hydrogen-like ions, and 63 rearranged ions whose
ground configuration changes by more than one electron on ionization (e.g. V 3d³4s² → V⁺ 3d⁴).

The configuration of each ion is an input. Inside the table it is the NIST ground configuration. For ions outside
it we use the Madelung order: all ions with Z > 110, and 258 ions with Z = 104–110 that the table lacks. These ions
enter no fit and no score, only the 7021-configuration checks (Sec. IV G) and predictions outside the table.

We report the mean absolute percentage error (MAPE) and the median absolute percentage error. The bounded models minimize
$$
\frac12\left[\sum_{i\in\mathrm{train}}\left(\ln\frac{\max(\mathrm{IE}_{i,\mathrm{pred}},10^{-6}y_i)}{y_i}\right)^2
+\lambda n_{\mathrm{train}}\sum_c(\delta\tau_c)^2\right],
$$
Here yᵢ is the NIST reference and n_train is the number of training rows. The 33-parameter model uses λ = 10⁻⁴. The 9-parameter model has no class deviations. This objective weights errors in energy ratios. The floor applies during fitting, and held-out scores use the raw predictions.

### B. Held-out splits

Every fitted model is refit on the training rows of each split with its own fitting routine:

| split | training rows | test / validation rows | n test rows | role |
|---|---|---|---|---|
| V1 | Z ≤ 36 | 37 ≤ Z ≤ 54 | 819 | selection |
| V2 | Z ≤ 44 | 45 ≤ Z ≤ 54 | 495 | selection |
| S1 | Z mod 5 ≠ 0 | Z mod 5 = 0 (unseen elements) | 1188 | selection |
| S3 | N mod 6 ≠ 0 | N mod 6 = 0 (unseen isoelectronic sequences) | 928 | selection |
| **S2** | Z ≤ 54 | **Z ≥ 55** | 4362 | extrapolation |

The final selection score is the mean MAPE over V1, V2, S1 and S3. We fixed the score before the final round and used it to compare candidates. We evaluated each frozen candidate on S2 for reporting. S2 excludes Z ≥ 55 from the coefficient fit. Those elements were available during model development and appear in S1 and S3, where they make up 913 of 1,188 and 703 of 928 test rows, respectively. Section III C describes how earlier development used heavy-element data.

As a retrospective check, we restricted S1 and S3 to Z ≤ 54 in both training and testing. The top four frozen models retained their order, with scores of 1.844 for the final model, 1.989 for the 28-parameter model, 2.094 for the bounded 9-parameter model and 2.118 for the best candidate from the second search.

We fit the bounded models with SciPy's trust-region reflective least-squares solver, Jacobian scaling, default convergence tolerances and at most 2,000 function evaluations. The starting values are τ_g = 0.3 and κ = 5, with all class deviations, penetration coefficients and Hund amplitudes set to zero. The solver constrains κ to [0, 100]. In evaluating Eq. (4) the code uses |κ| + 0.05, floors h at 10⁻⁹ and floors Z_eff at 10⁻³. The pocket fit uses the same solver without parameter bounds and allows 800 function evaluations.

In each fold the code excludes class deviations whose classes do not occur in training, and ties an absent screening group to the first group if needed. When training has no f removals, the code ties the f Hund amplitude and, where present, the f penetration coefficient to their d counterparts. In S2 the pocket, bounded and final fits have 8, 8 and 25 free parameters, respectively. The 1,485 training rows contain no f removal. The fitting details and convergence for this fold are given in Appendix B.

### C. History of the protocol

An earlier model used a core-screening bound selected after inspection of S2 and gave 19 % MAPE there. Without that bound, it gives 170 %. S2 also contributed to the selection score of an intermediate model. The screening classes and Hund term were designed using all rows. Known failures on heavy near-neutral atoms and the performance of the pocket formula informed the final search.

The final round explored about 57 variants, so its minimum selection score reflects a search over those candidates. Four subsequent variants tested a sign-preserving relativistic factor, a second-order charge term and orbital-specific values of κ. The sign-preserving factor raised the calculated Lr and Og energies, while the four selection scores ranged from 2.18 to 2.49 against 2.15 for the final model. The frozen specification for the four follow-up variants was fingerprinted before the runs.

### D. Computational reproducibility

Anthropic Claude assisted with the computational implementation and analysis under the author's direction. The tagged release provides the per-row inputs, independently implemented evaluator and refitting scripts used to check the numerical results.

The code at tag v1.0.1 reproduced the reported fitted predictions and validation scores with Python 3.13.0, NumPy 2.2.4 and SciPy 1.15.2. Across that run and a second environment (Python 3.11.9, NumPy 2.4.4 and SciPy 1.17.1), the final-model scores agree within 0.005 percentage points in every split. S2 gives 6.6031 and 6.6030 % MAPE, and the all-data fit gives 1.8742 % in both environments.

Some unbounded variants are sensitive to the least-squares path. The pocket formula's V1 error is 4.4·10⁶ % in one run and 4.35 % in the other. The 29-parameter linear-remainder V1 fit converges in one environment and diverges in the other. The 35-parameter linear-remainder model gives 57.2 and 56.5 % in S2.

---

## IV. RESULTS

### A. Baselines versus the final model

Every cross-model number in this section comes from one generated matrix with the row count in each cell, and comparisons between models always use the same rows.

**TABLE I.** MAPE in %. "All", "neutral" and "H-like" are from all-data fits; V1, V2, S1, S3 and S2 are held-out values
after refitting. Parameter-free models are not fitted, so their split columns are the error on those rows.

| model | fitted params | all (median) | neutral 1st IE | H-like | V1 | V2 | S1 | S3 | selection score | **S2** (median / neutral) |
|---|---|---|---|---|---|---|---|---|---|---|
| Bohr Ry Z²/n² | 0 | 1363 (172) | 2.3·10⁴ | 6.00 | 1050 | 1045 | 1317 | 1399 | 1203 | 1517 |
| Slater 1930, total-energy difference | 0 | 11.8 (7.48) | 51.8 | 6.00 | 13.4 | 14.4 | 11.6 | 12.4 | 12.9 | 11.6 (8.07 / 50.7) |
| Clementi–Raimondi, total-energy difference | 0 | 120 (18.7) | 2281 | 6.00 | 87.1 | 77.3 | 116 | 119 | 99.9 | 134 |
| First-order 1/Z series, completed square + rel/QED  | 0 | 69.8 (7.20) | 1105 | 0.0012 | 53.4 | 54.0 | 68.3 | 74.3 | 62.5 | 77.8 (– / 1772) |
| GSHM final (purely fitted) | 32 | 1.57 (0.74) | 7.61 | 0.19 | 34.1 | 1.65 | 1.59 | 1.70 | 9.77 | 170 (3.51 / 7393) |
| first-order σ₁ + linear remainder  | 35 | 1.48 (0.73) | 6.43 | 0.0012 | 26.4 | 1.48 | 1.52 | 1.65 | 7.76 | 57.2 (2.00 / 3831) |
| pocket formula (hand-calculable) | 8 | 4.68 (3.04) | 16.8 | 1.16 | 4.4·10⁶ or 4.35† | 2.55 | 4.62 | 5.24 | – or 4.19† | 11.3 (2.04 / 12.3) |
| bounded 9-parameter variant  | 9 | 2.90 (1.39) | 12.0 | 0.0012 | 2.16 | 1.95 | 2.90 | 3.05 | 2.51 | 7.80 (1.69 / 28.0) |
| **Screened Rydberg formula (final)** | **33** | **1.87 (0.94)** | **7.52** | **0.0012** | **3.09** | **1.60** | **1.91** | **2.00** | **2.15** | **6.60 (1.62 / 21.8)** |

† Optimizer-path dependent (Sec. III D): the V1 fit diverges in the frozen run and converges to 4.35 % in a second
software environment.

Slater's rules have an all-row MAPE of 11.8 %, 6.3 times that of the final model (1.87 %) and 4.1 times that of
the 9-parameter variant (2.90 %). Their median is 7.48 % against 0.94 %, and their S2 error is 11.6 % against 6.60 %, a factor
of 1.8.

The final model has the lowest selection score of all candidates (2.15). The next were the other developer's choice,
the best candidate of the second search (30 parameters), at 2.37, and the 28-parameter hierarchical variant at 2.37, with S2 errors
of 13.9 % and 8.47 %. The bound costs some accuracy inside the data, 1.87 % against 1.48 % for the linear-remainder model and 7.52 % against
6.43 % on neutral atoms, and in return it removes the catastrophic extrapolation failures.

### B. Errors by stratum

**TABLE II.** All-data fit, MAPE in %.

| model | N ≤ 10 | 11 ≤ N ≤ 36 | N ≥ 37 | Z ≥ 55 | removed d | removed f |
|---|---|---|---|---|---|---|
| Slater 1930 | 4.89 | 9.38 | 16.8 | 11.6 | 16.2 | 12.9 |
| pocket formula (8 p) | 2.37 | 2.76 | 7.38 | 4.7 | 3.67 | 11.5 |
| GSHM final (32 p) | 0.698 | 1.16 | 2.31 | 1.48 | 0.982 | 2.67 |
| linear remainder (35 p) | 0.463 | 1.08 | 2.28 | 1.58 | 1.17 | 2.58 |
| **final (33 p)** | **0.439** | **1.43** | **2.87** | **1.92** | **1.52** | **3.51** |

The error grows with the number of electrons and falls with ion charge; on ions of charge ≥ 3 the final model gives
1.61 %. For few-electron, highly charged ions the parameter-free exact series is already good, with a median of 0.7 %
for N ≤ 10 and 0.48 % MAPE for N/Z ≤ 0.2 with two terms. On neutral atoms the parameter-free LSDA ΔSCF solver reaches
3.30 % on the 54 first IEs with Z ≤ 54, and 0.80 % on all 171 ions with Z ≤ 18. It beats every closed form on neutral
atoms, but it is a numerical procedure and was run on only 207 rows.

### C. Heavy-element extrapolation (S2)

Fitted on Z ≤ 54 only, the final model predicts the 4362 ionization energies of Z = 55–110 with 6.60 % MAPE and a
1.62 % median. Its ancestors show what each ingredient contributes:

| model | what it adds | S2 MAPE (%) | S2 neutral (%) |
|---|---|---|---|
| GSHM final (fitted screening, no first-order σ₁) | – | 170 | 7393 |
| linear remainder (35 p) | first-order σ₁ as the large-Z anchor, linear remainder | 57.2 | 3831 |
| final | + saturation bound Z_a ≤ Z_eff ≤ Z, hierarchical shrinkage | **6.60** | **21.8** |
| Slater 1930 (0 p, nothing extrapolated) | – | 11.6 | 50.7 |

The 14-parameter ablation isolates the effect of the charge bound. With the bound, the selection score improved from 3.96 to 2.91 and the S2 MAPE decreased from 9.43 to 5.53 %. The final model gives 6.4 % on positive ions in S2 and 21.8 % on the 54 neutral atoms. On those neutrals, the pocket formula gives 12.3 % and the bounded 9-parameter model gives 28.0 %. Figure 1 shows the per-element median error across the ionization stages.

Fig. 2 plots the selection score against S2 for all fitted candidates. Candidates with a low selection score
generally extrapolate well, but the relation is not monotone. One candidate with a worse selection score (3.73) has a lower S2 (6.03 %) than the final model. We did not promote it, because that would be selection on
S2.

![Figure 1](https://raw.githubusercontent.com/AwaisSDev/screened-rydberg-formula/v1.0.1/results/figures/paper_blind_s2_by_Z.png)

**FIG. 1.** Heavy-element extrapolation. Each point is the median absolute percentage error over all ion stages of one
element Z = 55–110. The three fitted models are fitted on Z ≤ 54 only; Slater's rules and the Kregar/Di Rocco SHM have
no fitted parameters. The S2 MAPEs, computed from refits with the project's validation code, reproduce Table I (final
6.603 %, linear-remainder model 57.233 %, pocket 11.334 %, Slater 11.638 %).

![Figure 2](https://raw.githubusercontent.com/AwaisSDev/screened-rydberg-formula/v1.0.1/results/figures/paper_selection_vs_blind.png)

**FIG. 2.** Selection score (mean of V1, V2, S1, S3; no S2 data, although S1 and S3 contain Z ≥ 55 rows) against
S2 MAPE  for every fitted candidate. The pocket formula is omitted because its
V1 fit diverged in the frozen run; that divergence depends on the optimizer path (Sec. III D), and with the converged V1 its
selection score would be 4.19. The dashed line is Slater's rules (0 parameters).

For three heavy p-block neutrals, the Z ≤ 54 refit gives 1.19 eV for Pb, 1.73 eV for Tl and 6.10 eV for Rn. Their NIST values are 7.42, 6.11 and 10.75 eV, respectively. The final model gives −3.33 eV for Lr. The fitted penetration coefficient makes the relativistic bracket negative for Lr even though the effective charge satisfies its bound. Third ionization energies for 23 lanthanide and actinide rows with 4f or 5f removal are about 2.0–2.5 times the reference values (mean ratio 2.2, median 2.1). For Er²⁺ the prediction is 55.65 eV against 22.7 eV. The light-element fit has no examples of f removal.

### D. Hydrogen-like ions: correction layers

**TABLE III.** 110 H-like ions, Z = 1–110.

| layer | MAPE (%) | median (%) | max (%) |
|---|---|---|---|
| Bohr Ry Z² | 6.0 | 4.2 | 19.5 |
| (a) Dirac, point nucleus | 0.190 | 0.118 | 0.91 |
| (b) + recoil + finite nuclear size | 0.113 | 0.109 | 0.248 |
| (c) + one-loop QED (Uehling computed; F_SE from [30]) | 0.00117 | 0.000154 | 0.0096 |
| (d) as (c) but with the closed-form Zα expansion of F_SE | 0.354 | 0.191 | 1.18 |

The NIST H-like reference values are themselves computed from the same QED theory, so layer (c) shows consistency
with that source rather than independent validation. The remaining 10⁻⁵–10⁻⁴ residual at high Z is the omitted
two-loop QED, nuclear-polarisation and recoil-QED terms.

### E. Head-to-head with published screened hydrogenic models

We could specify two published SHMs fully from articles we were able to read: the parameter-free Kregar/Di Rocco
model [19], [21], implemented from its definitions, and the relativistic model of Mendoza et al. [16], implemented
from its published 19 × 19 table of fitted screening constants. The constants of More [11] and of Faussurier et al.
[12] are in papers we could not access, and we found no verifiable reprint of their tables. We did not reconstruct
them from memory.

#### 1. Kregar/Di Rocco SHM (parameter-free; all 5847 rows)

Our implementation follows the published definitions: screening from hydrogenic densities with an exchange
correction, iterated to self-consistency; energies E = −Σ q_i Z_i²/2n_i²; and non-relativistic, Pauli and Dirac
variants. Its same-shell Z → ∞ screening constants reproduce every printed digit (e.g. 1s 0.3125, 2p 0.3492), and its
total energies agree with the published table within 0.71 %. Its cross-shell constants differ by 0.011 on average (at
most 0.053), because the original model gives the coefficients as explicit expressions in an earlier paper that we could not access [19]. Valence IEs
of near-neutral ions come out 3–5 eV higher than the printed model values; for Ar I we get 18.96 eV against 14.72 eV
printed. Our near-neutral numbers therefore describe the model as defined, not the authors' code.

**TABLE IV.** Same 5847 rows, same scorer, MAPE in %. For the 0-parameter models the S2
column is the error on the Z ≥ 55 rows; for the fitted models it is the S2 refit.

| model | params | all (median) | neutral 1st IE | H-like | charge ≥ 3 | S2 (Z ≥ 55) |
|---|---|---|---|---|---|---|
| Kregar/Di Rocco SHM, non-relativistic | 0 | 13.6 (2.34) | 230 | 6 | – | 15.1 |
| Kregar/Di Rocco SHM + Pauli | 0 | 12.6 (1.79) | 225 | 1.16 | – | 13.9 |
| Kregar/Di Rocco SHM + Dirac | 0 | 12.5 (1.71) | 224 | 0.19 | 4.68 | 13.6 |
| Slater 1930 | 0 | 11.8 (7.48) | 51.8 | 6 | 10.2 | 11.6 |
| pocket formula | 8 | 4.68 (3.04) | 16.8 | 1.16 | – | 11.3 |
| **final** | **33** | **1.87 (0.94)** | **7.52** | **0.0012** | **1.61** | **6.6** |

Because of the valence discrepancy above, the 224 % neutral-atom figure probably overstates the error of the authors'
own model on neutral atoms. The parameter-free SHM works well for ionised species, with a median of 1.54 % for
charge ≥ 3. It fails near neutrality: 37 of its 5847 predictions are zero or negative, all for ions of charge 0–4 with
an open d or f shell. Where the Z → ∞ limit dominates, parameter-free and exact-σ₁ models both work. Near neutrality
every parameter-free hydrogenic model degrades, and the fitted remainder is what makes the formula useful there, at
the price of 8–33 parameters. The bounded fitted formula extrapolates better (6.6 %) than the parameter-free SHM scores
on the same Z ≥ 55 rows (13.6 %), while the unbounded fitted models extrapolate worse (57 % and 170 %).

#### 2. Mendoza et al. 2011 (published constants; 5011 covered rows)

We transcribed the relativistic nlj screening constants of [16] (the 19 × 19 matrix σ_kk′, subshells 1s½ to 5p3/2)
from the two constants tables of the authors' open-access deposit of the article (https://oa.upm.es/11165/), and implemented the
model as published: Dirac energies of screened charges, Q_k = Z − Σ_k′ σ_kk′(P_k′ − δ_kk′), and
IE = E_T(N−1) − E_T(N) with NIST ground configurations. The implementation reproduces six of the paper's printed
tables to their rounding, the 84 IEs of its third table to ≤ 0.023 % and its fourth to eighth tables to ≤ 0.16 %
. We fitted no parameter.

Four caveats apply. The authors fitted the constants with a genetic algorithm to NIST and FAC energies of
isoelectronic sequences from He to Eu, with Z up to 92, which overlaps our test rows, so no split is held out for
this model. Neutral atoms and singly charged ions were excluded from their fit. The constants were optimised for
ionization and excitation energies together, so an IE-only score is not what they were optimised for. And the tables
stop at 5p3/2, so 836 rows (Z ≥ 55, ground configurations with 5d, 5f, 6s, 6p, 6d or 7s electrons) have no
prediction. The comparison is therefore restricted to the 5011 covered rows.

**TABLE V.** Comparison on the 5,011 rows covered by Mendoza et al. The two screened Rydberg variants use their all-data fits. The Mendoza column uses the published constants.
Cells: mean / median absolute percentage error [n].

| rows | Screened Rydberg (final, 33 p) | bounded 9-parameter  | Mendoza et al. 2011 |
|---|---|---|---|
| all covered rows | **1.62 / 0.78** [5011] | 2.63 / 1.19 | 2.82 / 0.85 |
| ions only (Z > N) | **1.55 / 0.76** [4957] | 2.54 / 1.17 | 2.56 / 0.82 |
| charge ≥ 3 | **1.45 / 0.73** [4837] | 2.43 / 1.14 | 2.27 / 0.77 |
| N ≤ 10 | 0.44 / 0.23 [1048] | 0.51 / 0.30 | **0.40 / 0.17** |
| 11 ≤ N ≤ 36 | **1.43** / 0.82 [2275] | 2.12 / 1.17 | 1.82 / **0.61** |
| N ≥ 37 | **2.62 / 1.51** [1688] | 4.65 / 3.52 | 5.68 / 2.48 |
| Z ≥ 55 | **1.57 / 0.72** [3526] | 2.30 / 1.08 | 2.74 / 1.00 |
| H-like | **0.0012** [110] | 0.0012 | 0.19 |
| experimental | **4.37** [236] | 7.17 | 11.3 |
| neutral atoms (outside Mendoza's fit range) | 8.37 [54] | 11.5 | 27.1 |
| 99th percentile / max APE | 11.3 / 30.4 | 14.8 / 38.0 | 28.4 / 119 |
| rows within 5 % | 92.2 % | 83.8 % | 86.4 % |

On the ions it covers, the 33-parameter formula is competitive with the published constants of Mendoza et al., not
decisively better. Its mean error is lower (1.62 % vs 2.82 %), its median is similar (0.78 % vs 0.85 %), and it has
far fewer large misses (99th percentile 11 % vs 28 %). Mendoza et al. are more accurate for few-electron ions (N ≤ 10:
0.40 % vs 0.44 %) and have the lower median for 11 ≤ N ≤ 36. Row by row, the formula is closer to NIST on 51.3 % of
the covered rows. The 9-parameter variant matches their mean on ions (2.54 % vs 2.56 %) with a larger median.

The two models differ in size and scope. Mendoza et al. publish a 19 × 19 matrix with 331 non-zero constants, fitted
by the authors; we count these as published numbers rather than independent degrees of freedom, and they are the only
model-specific numbers our implementation of their IE prescription uses. The formula has 33 global parameters and was
also validated on held-out splits. Their model also yields excitation energies and orbital properties and is used in
plasma codes, while ours gives only ionization energies. The neutral-atom row lies outside the range they fitted and
is shown for completeness. The experimental-row value here (236 rows) differs from the all-row value of Sec. III A (4.63 %
on 311 rows) only because the row sets differ.

A comparison with Dirac–Fock ionization energies [29] on the same rows is left for future work.

### F. First-order screening constants compared with Slater's

**TABLE VI.** The first-order ionization coefficient used in the model, its corresponding screening constant, and Slater's value for selected neutral-atom configurations. Energies are in hartree. The repository gives the coefficients for all 5,847 rows.

| N | configuration | removed | ΔE₁ used | σ₁ from Eq. (2) | σ (Slater) |
|---|---|---|---|---|---|
| 2 | 1s² | 1s | −0.625000 | 0.6250 | 0.30 |
| 3 | 1s²2s | 2s | −0.397805 | 1.5912 | 1.70 |
| 4 | 1s²2s² | 2s | −0.536469 | 2.1459 | 2.05 |
| 6 | 1s²2s²2p² (³P) | 2p | −0.931338 | 3.7254 | 2.75 |
| 8 | 1s²2s²2p⁴ | 2p | −1.308370 | 5.2335 | 3.45 |
| 10 | 1s²2s²2p⁶ | 2p | −1.636495 | 6.5460 | 4.15 |
| 11 | [Ne]3s | 3s | −0.865071 | 7.7856 | 8.80 |
| 18 | [Ne]3s²3p⁶ | 3p | −1.407535 | 12.6678 | 11.25 |
| 19 | [Ar]4s | 4s | −0.879639 | 14.0742 | 16.80 |
| 29 | [Ar]3d¹⁰4s | 4s | −1.347129 | 21.5541 | 25.30 |
| 36 | [Ar]3d¹⁰4s²4p⁶ | 4p | −1.667284 | 26.6765 | 27.75 |

For the N = 4, 6 and 18 entries, the coupled-configuration calculation changes ΔE₁ from the single-configuration result. The table reports the energy difference used in Eq. (2), with both the parent and ion treated according to Sec. II A. In the full benchmark, 2,137 rows (36.5 %) use a coefficient that differs from the single-configuration result because of configuration mixing.

Slater's rules describe orbital screening in neutral atoms. The coefficient σ₁ describes first-order screening in the large-Z limit of the selected configuration. For Ne 2p, σ₁ is 6.55 and Slater's value is 4.15. For Na 3s, σ₁ is 7.79, Slater's value is 8.80, and the screening inferred from the measured IE is 9.16. The fitted remainder D accounts for some of the difference near neutrality.

![Figure 3](https://raw.githubusercontent.com/AwaisSDev/screened-rydberg-formula/v1.0.1/results/figures/fp_sigma_abinitio_vs_slater.png)

**FIG. 3.** Exact first-order screening σ₁ against Slater's σ for neutral-atom configurations.

### G. Worked examples and coverage

For the first IE of oxygen (1s²2s²2p⁴ → 2p³, NIST 13.618 eV), σ₁ = 5.23348 and T = 3.3496. With h = 1.76652 this
gives D = 0.71285 and Z_eff = 2.05367, which lies between Z_a = 1 and Z = 8. The hydrogenic term is 14.3457 eV, or
14.3162 eV after relativity, and the Hund term is −0.8365 eV, so IE = 13.479 eV, an error of −1.02 %.

Nitrogen (1s²2s²2p³ → 2p², NIST 14.534 eV) has a half-filled shell. Here σ₁ = 4.37867 and T = 2.9470; with
h = 1.62133, D = 0.63782 and Z_eff = 1.98351. The hydrogenic term is 13.3822 eV, or 13.3626 eV after relativity. The
Hund term is +0.8365 eV, since K_p(3) = +1.2 has the opposite sign to oxygen's, and IE = 14.199 eV, an error of
−2.31 %.

For Mg²⁺ (NIST 80.144 eV) the formula gives 78.63 eV (−1.88 %).

**TABLE VII.** Case studies: first IEs of six neutral atoms, with every intermediate quantity, for the three named
models. Generated by a script that asserts that the components reproduce the production code to 10⁻⁹. D is the screening remainder. The relativistic
factor is F_{n,j}·R for the σ₁ models (R = 1 for the 9-parameter variant) and the Sommerfeld bracket for the pocket formula.

| atom (removed) | model | σ₁ | ν_g (same, in, core, df, out) | T | h | D | Z_eff | Ry Z_eff²/n² (eV) | rel. factor | Hund (eV) | IE (eV) | NIST (eV) | error |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| O (2p) | final | 5.2335 | 3, 4, 0, 0, 0 | 3.3496 | 1.7665 | 0.7128 | 2.0537 | 14.3457 | 0.99794 | −0.8365 | **13.479** | 13.618 | −1.02 % |
| O (2p) | 9-parameter | 5.2335 | 3, 4, 0, 0, 0 | 3.0925 | 1.7665 | 0.6173 | 2.1492 | 15.7116 | 1.00002 | −1.4702 | **14.241** | 13.618 | +4.58 % |
| O (2p) | pocket | – | 3, 4, 0, 0, 0 | – | – | 6.1394* | 1.8606 | 11.7747 | 1.00001 | −2.0735 | **9.701** | 13.618 | −28.76 % |
| N (2p) | final | 4.3787 | 2, 4, 0, 0, 0 | 2.9470 | 1.6213 | 0.6378 | 1.9835 | 13.3822 | 0.99853 | +0.8365 | **14.199** | 14.534 | −2.31 % |
| N (2p) | 9-parameter | 4.3787 | 2, 4, 0, 0, 0 | 2.8578 | 1.6213 | 0.5691 | 2.0522 | 14.3258 | 1.00001 | +1.4702 | **15.796** | 14.534 | +8.68 % |
| N (2p) | pocket | – | 2, 4, 0, 0, 0 | – | – | 5.2632* | 1.7368 | 10.2598 | 1.00001 | +2.0735 | **12.333** | 14.534 | −15.14 % |
| Na (3s) | final | 7.7856 | 0, 8, 2, 0, 0 | 7.1802 | 2.2144 | 1.1877 | 2.0266 | 6.2091 | 0.99905 | 0 | **6.203** | 5.139 | +20.70 % |
| Na (3s) | 9-parameter | 7.7856 | 0, 8, 2, 0, 0 | 10.6892 | 2.2144 | 1.3219 | 1.8925 | 5.4142 | 1.00005 | 0 | **5.414** | 5.139 | +5.36 % |
| Na (3s) | pocket | – | 0, 8, 2, 0, 0 | – | – | 8.9608* | 2.0392 | 6.2862 | 1.00006 | 0 | **6.287** | 5.139 | +22.33 % |
| Ca (4s) | final | 14.6706 | 1, 8, 10, 0, 0 | 24.4604 | 4.3294 | 2.8939 | 2.4356 | 5.0444 | 0.99659 | 0 | **5.027** | 6.113 | −17.77 % |
| Ca (4s) | 9-parameter | 14.6706 | 1, 8, 10, 0, 0 | 34.5745 | 4.3294 | 3.0747 | 2.2548 | 4.3233 | 1.00005 | 0 | **4.323** | 6.113 | −29.28 % |
| Ca (4s) | pocket | – | 1, 8, 10, 0, 0 | – | – | 17.5935* | 2.4065 | 4.9248 | 1.00006 | 0 | **4.925** | 6.113 | −19.43 % |
| Fe (4s) | final | 19.1852 | 1, 14, 10, 0, 0 | 30.9931 | 5.8148 | 3.8109 | 3.0039 | 7.6732 | 0.99190 | 0 | **7.611** | 7.902 | −3.69 % |
| Fe (4s) | 9-parameter | 19.1852 | 1, 14, 10, 0, 0 | 38.1569 | 5.8148 | 3.8852 | 2.9296 | 7.2983 | 1.00009 | 0 | **7.299** | 7.902 | −7.64 % |
| Fe (4s) | pocket | – | 1, 14, 10, 0, 0 | – | – | 22.8597* | 3.1403 | 8.3855 | 1.00011 | 0 | **8.386** | 7.902 | +6.12 % |
| Pb (6p) | final | 63.7240 | 1, 20, 60, 0, 0 | 153.9342 | 17.2760 | 13.1422 | 5.1339 | 9.9612 | 0.79963 | +0.0465 | **8.012** | 7.417 | +8.02 % |
| Pb (6p) | 9-parameter | 63.7240 | 1, 20, 60, 0, 0 | 189.5551 | 17.2760 | 13.3197 | 4.9564 | 9.2843 | 1.00019 | +0.0817 | **9.368** | 7.417 | +26.31 % |
| Pb (6p) | pocket | – | 1, 20, 60, 0, 0 | – | – | 76.6038* | 5.3962 | 11.0052 | 1.00023 | +0.1152 | **11.123** | 7.417 | +49.97 % |

\*Pocket formula: total screening Σ s_g ν_g + t(N−1)/(Z_a+κ); it has no σ₁ and no bound.

For s removal (Na, Ca, Fe) the IE is the screened Rydberg term times relativistic factors within about 1 % of unity;
no model in this paper adds an s-type correction. The final model is the most accurate of the three on O, N, Ca, Fe
and Pb, the 9-parameter variant only on Na, and the pocket formula on none. Both bounded models fail on Ca (−17.8 % and −29.3 %).
For Pb, σ₁ = 63.72 (Fig. 3), while the total screening σ₁ + D is 76.87.

We evaluated the public API for every Z = 1–118 and every N = 1–Z, 7021 values. All are finite and positive, with no
crashes. There are 22 violations of the monotonicity IE(Z, N−1) > IE(Z, N): 6 at Pt–Bi, caused by 4f/5s ordering,
and 16 at Rf–Ds, where the input ground configuration jumps between neighbouring ions (e.g. Rf N = 68 is 4f¹²6s² and
N = 69 is 4f¹⁴5d¹).

Above Z = 110 the predictions are qualitative. The 7p neutrals come out too low: Og is predicted at 3.66 eV, far below
its lighter congener Rn (NIST 10.75 eV), again because of the negative r_c.

---

## V. DISCUSSION

### A. Relation to earlier work

The perturbation calculation follows Layzer [4], [5], with angular factors from standard atomic-structure methods [32], [33]. Slater, Mayer and More [1], [10], [11] established screened hydrogenic models, and later work calculated screening as a function of Z and N [17], [19]. The dependence on charge in Sec. II C follows the kind of isoelectronic regularity Edlén discussed [8]. Gil and Gonzalez [34] used large-Z coefficients and information near the anionic threshold to build expressions for individual sequences. In the present formula, the charge bound and shared parameters give a single fit across the sequences.

In Sec. IV C, imposing the charge bound on the 14-parameter variant reduced its heavy-element holdout error from 9.43 % to 5.53 %. The two unbounded predecessors fitted the full dataset more closely, then gave much larger errors when fitted through Xe and tested on heavier elements. On the 5,011 rows covered by Mendoza et al., our 33-parameter model gives 1.62 % MAPE against 2.82 % with their published constants. It is closer to NIST on 51.3 % of the individual rows. The per-row screening inputs record the treatment of configuration mixing and rearrangement.

### B. Where the formula fails

Heavy near-neutral atoms, alkaline earths and noble gases are the main failure. The neutral first-IE MAPE in S2 is
21.8 %, and the all-data neutral MAPE is 7.5 % (6.4 % for the linear-remainder model). Even with all data fitted the ns² alkaline earths are too low (Ca −17.8 %, Sr −14.8 %, Ba −8.4 %), Rn is too low
by 24.6 %, and Na is too high by 20.7 % (Table VII). Pb's small all-data error (+8.0 %) is partly a cancellation. Its
Rydberg term alone is 9.96 eV (+34 % against NIST 7.42 eV); the relativistic bracket, 0.80 because r_p½ is negative,
lowers it to 7.97 eV (+7.4 %), and the final IE is 8.01 eV (Table VII). A term of the
wrong physical sign is cancelling an overestimate. Valence screening in a neutral atom is an all-order,
non-perturbative effect, and the parameter-free LSDA ΔSCF does better on neutral atoms (3.3 % for Z ≤ 54).

The relativistic term is unbounded. The fitted r_c are all negative (−0.45 to −1.47), opposite to the direct
relativistic contraction of s and p½ electrons. Because the bracket is not bounded, the Z ≤ 54 fit gives a negative
Lr and low superheavy 7p IEs. A bounded relativistic term chosen on V1/V2/S1/S3 alone is the obvious next step; the
first attempt (Sec. III C) gave positive energies but increased the selection error.

f-electron removal is the least accurate class, with 3.5 % on all data and third IEs about 2.0–2.5 times too high
(mean 2.2) in S2.

The formula has one Hund term per removed electron and no term-dependent multiplet energies, and ions whose ground
configuration rearranges on ionization are described by single-configuration inputs. These limits also cause the 22
monotonicity violations.

19 of the 33 parameters are shrunk class deviations. The bounded 9-parameter variant (selection 2.51,
S2 7.80 %, all data 2.90 %; parameters in Appendix A) is a reasonable alternative with fewer parameters, though
it was not the pre-registered winner.

Most NIST values are labelled theoretical or semi-empirical (4617 + 919 of 5847), so agreement with them is partly
agreement with other theory.

### C. Higher orders of the 1/Z expansion

Electron–electron repulsion couples the electron coordinates. Already at second order, evaluating the perturbation sum involves the hydrogenic continuum [6]. The correction D gives a compact approximation for effects beyond the first-order screening term. Its charge bound constrains the contribution of D across an isoelectronic sequence.

---

## VI. CONCLUSIONS

The bounded correction improves heavy-element extrapolation in the tested screening model. Fitted to all 5,847 NIST values, the 33-parameter formula gives 1.87 % MAPE. With coefficients fitted on Z ≤ 54, it gives 6.60 % on heavier elements, compared with 11.6 % for Slater's rules on the same rows.

Heavy neutral atoms are the main exception. The 33-parameter fit gives 21.8 % MAPE on that subset and a negative first ionization energy for Lr. The 8-parameter formula gives 12.3 % there. The reported errors and the supplied per-row inputs show which regimes the approximation describes and allow the fits to be repeated.

---

## DATA AND CODE AVAILABILITY

The [v1.0.1 release](https://github.com/AwaisSDev/screened-rydberg-formula/tree/v1.0.1) (commit c7c84230347907884e0357f7f9ac25176732b85a) contains the NIST data, per-row inputs, fitted parameters, predictions, versioned figures and validation scripts. The project cites the Zenodo archive doi:10.5281/zenodo.23211016. The reference implementation evaluates Eqs. (3) and (4) from the exported inputs and reproduces the saved predictions to floating-point precision. The repository includes a command-line and Python interface for Z ≤ 118 and 1 ≤ N ≤ Z.

## ACKNOWLEDGMENTS

The computations, code, analysis and initial manuscript draft used Anthropic Claude under the author's direction. Claude assisted with the reproducibility audit, and OpenAI Codex assisted with manuscript revisions. The author designed and directed the study and is responsible for the content. No AI system is listed as an author.

---

## REFERENCES

[1] J. C. Slater, Atomic shielding constants, Phys. Rev. **36**, 57 (1930).

[2] E. Clementi and D. L. Raimondi, Atomic screening constants from SCF functions, J. Chem. Phys. **38**, 2686 (1963).

[3] E. Clementi, D. L. Raimondi, and W. P. Reinhardt, Atomic screening constants from SCF functions. II. Atoms with 37 to 86 electrons, J. Chem. Phys. **47**, 1300 (1967).

[4] D. Layzer, On a screening theory of atomic spectra, Ann. Phys. (N.Y.) **8**, 271 (1959), doi:10.1016/0003-4916(59)90023-5.

[5] D. Layzer, Z. Horák, M. N. Lewis, and D. P. Thompson, Second-order Z-dependent theory of many-electron atoms, Ann. Phys. (N.Y.) **29**, 101 (1964), doi:10.1016/0003-4916(64)90192-7.

[6] C. W. Scherr and R. E. Knight, Two-electron atoms III. A sixth-order perturbation study of the 1¹S ground state, Rev. Mod. Phys. **35**, 436 (1963), doi:10.1103/RevModPhys.35.436.

[7] A. Dalgarno and A. L. Stewart, A perturbation calculation of properties of the helium iso-electronic sequence, Proc. R. Soc. Lond. A **247**, 245 (1958), doi:10.1098/rspa.1958.0182.

[8] B. Edlén, Atomic spectra, in *Handbuch der Physik*, Vol. 27, *Spectroscopy I*, edited by S. Flügge (Springer, Berlin, 1964), pp. 80–220, doi:10.1007/978-3-662-35391-2_2.

[9] U. I. Safronova, I. Yu. Tolstikhina, R. Bruch, T. Tanaka, F. Hao, and D. Schneider, Screening theory for transition energies of highly charged ions, Phys. Scr. **47**, 364 (1993), doi:10.1088/0031-8949/47/3/007.

[10] H. Mayer, *Methods of Opacity Calculations*, Los Alamos Scientific Laboratory Report No. LA-647 (1947).

[11] R. M. More, Electronic energy levels in dense plasmas, J. Quant. Spectrosc. Radiat. Transf. **27**, 345 (1982), doi:10.1016/0022-4073(82)90127-3.

[12] G. Faussurier, C. Blancard, and A. Decoster, New screening coefficients for the hydrogenic ion model including l-splitting for fast calculations of atomic structure in plasmas, J. Quant. Spectrosc. Radiat. Transf. **58**, 233 (1997), doi:10.1016/S0022-4073(97)00018-6.

[13] G. Faussurier, C. Blancard, and P. Renaudin, Equation of state of dense plasmas using a screened-hydrogenic model with l-splitting, High Energy Density Phys. **4**, 114 (2008).

[14] P. Martel, J. G. Rubiano, J. M. Gil, L. Doreste, and E. Mínguez, Analytical expressions for the n-order momenta of charge distribution for ions, J. Quant. Spectrosc. Radiat. Transf. **60**, 623 (1998), doi:10.1016/S0022-4073(97)00226-4.

[15] J. G. Rubiano, R. Rodríguez, J. M. Gil, F. H. Ruano, P. Martel, and E. Mínguez, A screened hydrogenic model using analytical potentials, J. Quant. Spectrosc. Radiat. Transf. **72**, 575 (2002), doi:10.1016/S0022-4073(01)00142-X.

[16] M. A. Mendoza, J. G. Rubiano, J. M. Gil, R. Rodríguez, R. Florido, P. Martel, and E. Mínguez, A new set of relativistic screening constants for the screened hydrogenic model, High Energy Density Phys. **7**, 169 (2011), doi:10.1016/j.hedp.2011.04.006.

[17] M. Kregar, The virial and the independent particle models of the atom, Phys. Scr. **29**, 438 (1984), doi:10.1088/0031-8949/29/5/005.

[18] M. Kregar, The virial as the atomic model potential energy operator, Phys. Scr. **31**, 246 (1985), doi:10.1088/0031-8949/31/4/005.


[19] J. Pomarico, D. I. Iriarte, and H. O. Di Rocco, An efficient screening approach to be used in plasma modeling and ion-surface collision experiments, Braz. J. Phys. **35**, 130 (2005), doi:10.1590/S0103-97332005000100008.

[20] F. Lanzini and H. O. Di Rocco, Screening parameters for the relativistic hydrogenic model, High Energy Density Phys. **17**, 240 (2015), doi:10.1016/j.hedp.2015.08.002.

[21] H. O. Di Rocco and F. Lanzini, Breit and quantum electrodynamics energy contributions in multielectron atoms from the relativistic screened hydrogenic model, Braz. J. Phys. **46**, 175 (2016), doi:10.1007/s13538-015-0397-9.

[22] B. F. Rozsnyai, Relativistic Hartree-Fock-Slater calculations for arbitrary temperature and matter density, Phys. Rev. A **5**, 1137 (1972), doi:10.1103/PhysRevA.5.1137.

[23] H.-K. Chung, M. H. Chen, W. L. Morgan, Yu. Ralchenko, and R. W. Lee, FLYCHK: Generalized population kinetics and spectral model for rapid spectroscopic analysis for all elements, High Energy Density Phys. **1**, 3 (2005).

[24] A. J. Crilly *et al.*, SpK: A fast atomic and microphysics code for the high-energy-density regime, High Energy Density Phys. **48**, 101053 (2023), doi:10.1016/j.hedp.2023.101053.

[25] T. Koopmans, Über die Zuordnung von Wellenfunktionen und Eigenwerten zu den einzelnen Elektronen eines Atoms, Physica **1**, 104 (1934).

[26] W. Kohn and L. J. Sham, Self-consistent equations including exchange and correlation effects, Phys. Rev. **140**, A1133 (1965).

[27] S. Kotochigova, Z. H. Levine, E. L. Shirley, M. D. Stiles, and C. W. Clark, Local-density-functional calculations of the energy of atoms, Phys. Rev. A **55**, 191 (1997).

[28] S. J. Chakravorty, S. R. Gwaltney, E. R. Davidson, F. A. Parpia, and C. Froese Fischer, Ground-state correlation energies for atomic ions with 3 to 18 electrons, Phys. Rev. A **47**, 3649 (1993).

[29] G. C. Rodrigues, P. Indelicato, J. P. Santos, P. Patté, and F. Parente, Systematic calculation of total atomic energies of ground state configurations, At. Data Nucl. Data Tables **86**, 117 (2004), doi:10.1016/j.adt.2003.11.005.

[30] V. A. Yerokhin and V. M. Shabaev, Lamb shift of n = 1 and n = 2 states of hydrogen-like atoms, 1 ≤ Z ≤ 110, J. Phys. Chem. Ref. Data **44**, 033103 (2015).

[31] A. Kramida, Yu. Ralchenko, J. Reader, and NIST ASD Team, NIST Atomic Spectra Database (version 5.12) (National Institute of Standards and Technology, Gaithersburg, MD, 2024), https://physics.nist.gov/asd, doi:10.18434/T4W30F, accessed on or before 5 October 2026.

[32] R. D. Cowan, *The Theory of Atomic Structure and Spectra* (University of California Press, Berkeley, 1981).

[33] C. Froese Fischer, T. Brage, and P. Jönsson, *Computational Atomic Structure: An MCHF Approach* (Institute of Physics Publishing, Bristol, 1997).

[34] G. Gil and A. Gonzalez, Regularized perturbative series for the ionization potential of atomic ions, Can. J. Phys. **95**, 184–189 (2017), doi:10.1139/cjp-2016-0255.

---

## APPENDIX A: FITTED PARAMETERS (ALL-DATA FIT)

**TABLE VIII.** Fitted values of the final model (all-data fit).

| block | values |
|---|---|
| τ_g (same, in, core, df, out) | 0.3928, 0.7879, 2.2243, 2.5488, 10.5688 |
| κ | 1.7527 (used as \|κ\| + 0.05 = 1.8027) |
| δτ_c (19 classes) | listed per class in Table IX |
| r_c (s, p½, p3/2, d, f) | −0.4543, −0.8129, −1.1533, −0.8426, −1.4672 |
| x_l (p, d, f) | 0.2049, 0.4402, 0.4612 |

**Bounded 9-parameter variant (all-data fit).** Same
equation and inputs as the final model, with T = Σ_g τ_g ν_g (no class deviations), R = 1 (no relativistic
bracket), and the same F_{n,j}, μ and QED/FNS terms. Using these 4-decimal values instead of full precision changes
no IE by more than 0.002 %.

| block | values |
|---|---|
| τ_g (same, in, core, df, out) | 0.2347, 0.5971, 2.9563, 2.9515, 23.7087 |
| κ | 2.2091 (2.2591 as used) |
| x_l (p, d, f) | 0.3602, 0.4237, 0.8215 |

Metrics: all data 2.90 % (median 1.39 %), neutral 12.0 %, H-like 0.0012 %; V1 2.16, V2 1.95, S1 2.90, S3 3.05,
selection score 2.51; S2 7.80 % (Table I).

**TABLE IX.** Screening classes c and groups g of Sec. II B. (n, l) is the removed subshell and (n′, l′) the subshell of
another electron. Each class lies inside one group. "rows" is the number of the 5847 NIST rows with ν_c > 0. δτ_c is the fitted deviation, and τ_g + δτ_c is the coefficient of one electron of that class in T.

| group g | class c | target l | other electron (n′, l′) | rows | δτ_c | τ_g + δτ_c |
|---|---|---|---|---|---|---|
| same | same_s | s | (n′, l′) = (n, l) | 534 | −0.1552 | 0.2376 |
| same | same_p | p | (n′, l′) = (n, l) | 1713 | 0.0098 | 0.4026 |
| same | same_d | d | (n′, l′) = (n, l) | 1720 | 0.0004 | 0.3932 |
| same | same_f | f | (n′, l′) = (n, l) | 717 | 0.1457 | 0.5385 |
| in | sn_in_p | p | n′ = n, l′ = s | 2073 | −0.1133 | 0.6745 |
| in | n1_sp_sp | s, p | n′ = n − 1, l′ = s, p | 2912 | −0.3916 | 0.3963 |
| in | n1_sp_d | s, p | n′ = n − 1, l′ = d | 1248 | 0.3009 | 1.0888 |
| in | n1_sp_f | s, p | n′ = n − 1, l′ = f | 386 | 0.2042 | 0.9921 |
| core | n2_sp_sp | s, p | n′ = n − 2, l′ = s, p | 2083 | −0.2195 | 2.0048 |
| core | n2_sp_df | s, p | n′ = n − 2, l′ = d, f | 668 | −0.0622 | 2.1621 |
| core | core_sp | s, p | n′ ≤ n − 3 | 1311 | 0.2828 | 2.5070 |
| df | d_near | d | n′ = n or n − 1, l′ = s, p | 1938 | −0.6962 | 1.8526 |
| df | n1_d_d | d | n′ = n − 1, l′ = d | 1078 | −0.2689 | 2.2799 |
| df | n1_d_f | d | n′ = n − 1, l′ = f | 391 | 0.3286 | 2.8773 |
| df | f_near | f | n′ = n or n − 1, l′ = s, p, d | 778 | 0.5476 | 3.0964 |
| df | n1_f_f | f | n′ = n − 1, l′ = f | 201 | −0.0918 | 2.4569 |
| df | core_df | d, f | n′ ≤ n − 2 | 2716 | 0.1812 | 2.7300 |
| out | out_d | d | n′ > n | 15 | −0.0176 | 10.5512 |
| out | out_f | f | n′ > n | 294 | 0.0173 | 10.5861 |
| out | sn_out | any | n′ = n, l′ > l | 0 | none | 10.5688 |
| out | out_sp | s, p | n′ > n | 0 | none | 10.5688 |

**Pocket formula (8 parameters, all-data fit).** This is the only model called "pocket
formula" in this paper.

$$\begin{aligned}
Z_\mathrm{eff} &= Z - \sum_g s_g\nu_g - t\,\frac{N-1}{Z-N+1+\kappa},\\
\mathrm{IE}&=\mathrm{Ry}\,\frac{Z_\mathrm{eff}^2}{n^2}\Big[1+\frac{(Z_\mathrm{eff}\alpha)^2}{n^2}\Big(\frac{n}{j+\tfrac12}-\frac34\Big)\Big]+\mathrm{Ry}\,\frac{x\,K_l(k)}{n^2}
\end{aligned} \tag{A1}
$$

The ν_g are the five group counts of Sec. II B. The fitted values are s_same 0.7499, s_in 0.7514, s_core 0.8432, s_df 0.8408, s_out 1.0497, t 1.3725, κ 9.815
(9.865 as used) and x 0.508.


## APPENDIX B: HEAVY-ELEMENT REFITS

The S2 fit uses 1,485 rows with Z ≤ 54. Predictions are evaluated on 4,362 rows with Z ≥ 55, including 54 neutral atoms. The audit reproduced the repository fit on the tagged release.

**TABLE X.** Default S2 refits. The costs use the fitted objective, including the class penalty where applicable.

| model | free fitted parameters | function evaluations | termination | cost | negative IEs on S2 |
|---|---:|---:|---|---:|---:|
| 8-parameter pocket | 8 | 8 | function tolerance | 2.488767 | 0 |
| 9-parameter bounded | 8 | 11 | function tolerance | 1.123751 | 0 |
| 33-parameter final | 25 | 20 | parameter tolerance | 0.415051 | 1 |

**TABLE XI.** Sensitivity to starting values and solver choice under the same model and objective. Ranges cover completed runs. The 33-parameter model gives a negative IE for Lr in every run shown.

| model | completed fits | S2 MAPE (%) | neutral S2 MAPE (%) |
|---|---:|---:|---:|
| 8-parameter pocket | 20 | 11.334 | 12.336 |
| 9-parameter bounded | 31 | 7.798–8.048 | 27.96–28.35 |
| 33-parameter final | 31 | 6.518–6.626 | 21.58–22.35 |

The audit also varied the class penalty in the final model. Table XII presents the diagnostic results. These fits retain the same train and test rows. The reported fit uses λ = 10⁻⁴, which had the lowest selection score in the corresponding model search.

**TABLE XII.** Sensitivity of the final model to the penalty on class deviations.

| λ | S2 MAPE (%) | neutral S2 MAPE (%) | negative IEs on S2 |
|---|---:|---:|---:|
| 0 | 2086 | 108213 | 1 |
| 10⁻⁶ | 14.95 | 217.8 | 1 |
| 10⁻⁵ | 9.85 | 48.8 | 1 |
| 3 × 10⁻⁵ | 8.33 | 29.9 | 1 |
| 10⁻⁴ | 6.60 | 21.76 | 1 |
| 3 × 10⁻⁴ | 5.88 | 31.4 | 2 |
| 10⁻³ | 5.69 | 41.8 | 4 |
| 10⁻² | 5.58 | 46.9 | 5 |

The aggregate error can fall while predictions for heavy neutral atoms worsen. Without the f-to-d ties, the training objective is unchanged at the displayed precision, while S2 MAPE rises to 487 % and 779 held-out predictions become negative. The ties therefore materially affect predictions in an orbital class absent from training.
