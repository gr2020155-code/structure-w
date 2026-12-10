# The atom chain: levels, places and periods

8 December 2026 · Theory: Hrachya Danielyan

This file translates the matrix records from 6–8 December on the atom: the electron's spin, hydrogen levels, the places on a level, the fine structure, the magnetic factors, the periods of the table and the first attempts at many-electron atoms. It is a reading aid. The authoritative text is the Russian matrix [`system/matrix.json`](../system/matrix.json). If the two differ, the matrix is right. How to read IDs and statuses, and the data and fit rules: see [`particles_chain.md`](particles_chain.md).

**One more rule (author, 8 December, A-157).** Deriving in W what official science has already derived is good: the explanations differ. Official science can be locally right, and this is proven; its theories fail at boundary states and in explanations. So when a W result repeats an official one (Bohr, Sommerfeld, Dirac, Landé, Madelung), this is a plus, not an objection. What must be checked is whether the W explanation stands on the postulates.

**Words for W objects.**
- *Loop*: the path of the electron in the atom between two acts it shares with the proton.
- *Transition*: the unit after which the atom is in the same state again. It carries one shared act.
- *Lagging cycles*: how many cycles the atom falls behind the global figure-eight in one transition (V-213, V-503).
- *Closure number L*: the integer that closes a turning loop by direction. It includes the electron's own half-turn.
- *Own moment ℓ*: the moment of the loop itself, which sets its shape: how close it comes to the nucleus.
- *Place*: one state of the atom. One place, one electron (V-38, candidate).

## The chain at a glance

| Step | What | Records | Status |
| --- | --- | --- | --- |
| 1 | Electron spin ħ/2: inertia is split equally because there is no privileged choice | A-152, A-153, V-499 | derived |
| 2 | "Far from the proton" is not defined inside the atom | V-502 | derived |
| 3 | Level number k is an integer number of lagging cycles per transition | V-503 | candidate |
| 4 | A level is one figure-eight with k lagging cycles: E = −13.6/k² eV, size k²·a₀ | V-506, R-187, X-16 | candidate |
| 5 | The binding lies wholly in the medium around the atom | V-507, R-188 | derived |
| 6 | Places per level 2, 8, 18, 32 and the fine structure of level 2 | V-508, R-189 | candidate |
| 7 | The electron's own half is subtracted: J = L − ½ | V-509, R-190 | candidate |
| 8 | Magnetic factors 2, 2/3, 4/3 | V-510, R-191 | candidate |
| 9 | Periods 2, 8, 8, 18, 18, 32 from the order "k + ℓ, then k" | V-511, R-192 | candidate |
| 10 | Depth is set by ℓ; the S loop is at the proton once per transition; hyperfine 1S/2S = 8 | V-512, R-193 | candidate |
| 11 | Many-electron atoms: where the outer electron sits | V-513 … V-529 | computed; d and f depth within 3 %, s within 1.7 %, p within 1.4 %; outer place 12 of 12; core α₁ 1.4 % from measured on average; s and p of heavy neutral atoms open |

## 1. The electron and the atom as single systems

**A-152 (author).** Inertia is split equally between the two ends of the lag exchange, because there is no privileged choice, and in such a case symmetry must hold.

**A-153 (author).** The electron is one system, like the atom: 1 + 1 ≠ 2 (A-107). The atom is not "electron + proton" like Lego; it is a new system.

**A-154 (author).** The atom closes at every step, always; otherwise it would fall apart. Symmetry is a consequence of non-contradiction.

**V-499 (derived, under V-12, V-212, V-274).** The electron's spin ħ/2 follows from the postulates.
1. The lag of a particle behind the global figure-eight is one exchange with two ends: one on the core, which moves along the circuit, and one on the global figure-eight, which does not (A-09, A-60).
2. There is no privileged choice (A-152), so inertia is split equally: half moves along the circuit. A-97, earlier an author's choice, now follows from A-152.
3. The electron is one system (A-153), so the moment of the circuit is (m/2)·c·R = ħ/2 at R = ħ/(mc). The charge moves whole, so μ = μ_B and g = 2.
4. Weak points: the circuit speed c and R = ħ/(mc) were chosen by data (V-12); the rule for adding the spins of parts stays a candidate.

**V-500, V-501 (computed; toy models).** Counting the contacts of the atom on one picture depends on the neighbourhood, not on the dimension. A closed path of the electron around the proton exists in a plane and not on a line. Neither model gives the levels or the shells.

**V-502 (derived, under V-12).** "Far" is not defined inside the atom.
1. Distance is a count of steps along a chain (V-491). There is no medium between the parts of the atom (A-62) and no void (A-06). So there is no chain to count between the electron and the proton. Their link is their own exchange, always one step (A-151).
2. The size a₀ = 137 circuit radii is not a gap between the parts. It is a count of the system itself: the transfer steps per transition (V-170). For the medium (light, other particles) the atom has size a₀.
3. Closure at every step (A-154) and one shared act per transition do not conflict. The first says the system is whole; the second is the lag of one cycle per transition, that is, the binding energy.

## 2. Hydrogen levels

**V-503 (candidate).** After a transition the system is in the same state (A-02, A-154). So the lag per transition is an integer number of cycles k; a fraction would leave a different state. k = 0 is no binding; k = 1 is the ground state.

**V-504 (contradiction) and X-16.** The reading "level n = n figure-eights with a loop of size a₀" gives the hydrogen lines, but its largest loop moment is μ_B/n. The Zeeman data (D-118) need μ_B already at n = 2. This reading is withdrawn.

**V-506 (candidate; R-187).** A level is one figure-eight with k lagging cycles.
1. **Derived** (under V-12). From the equations of V-170: β·A/R_e = k.
2. **Derived** (V-507). The 1/r binding lies wholly in the medium around the atom, with a factor of exactly 1. Per step, in units of mc²: motion β²/2 (A-39), binding −α·R_e/A.
3. **Reading.** The atom closes at every step and does not fall apart (A-154), so its size does not change from transition to transition: the energy is stationary in size.
4. **Computed** (R-187). Hence A = k²·a₀, β = α/k and E = −13.6/k² eV. The hydrogen lines of D-117 agree to 2·10⁻⁵. The largest loop moment is k·μ_B, which the Zeeman data allow.
5. **Chosen by data.** Of the readings, only this one is left: β = α on all levels is excluded by the lines, and the reading of V-504 by the magnetic data. Steps 2–4 repeat Bohr's derivation, so the result was known. What is W's own: the integer k from closure, the 1/r law through the medium (V-234), and the constant size from A-154.

**V-507 (derived; R-188).** The binding of the electron to the proton lies wholly in the medium around the atom.
1. The binding energy of two charges is the cross term of their shares in the cells (V-245, V-234). In a layer around the proton inside the atom (r < A), the continuations of the electron enter and leave equally (Gauss rule F1, V-109), and the proton's share is the same on all cells of the layer (F2, V-110). So the binding in such a layer is exactly zero. Outside (r > A) the continuations pass through, and the total is −e²/A.
2. So A-62 ("no medium between the parts"), in the sense of binding, follows from F1 and F2.
3. **Computed.** The zero holds per layer, not at every point. If A-62 were read as "no binding in the narrow region between the parts", the binding would be 1.285·e²/A, and the ground level would disagree with the data.
4. **By data** (D-119). A-62 cannot mean "no points of the medium inside the atom": the parts' own fields would vanish, about 3.4 MeV for the proton, while the atom's mass differs from the sum of its parts by 13.6 eV.

## 3. Places on a level, fine structure and magnetic factors

**V-508 (candidate; R-189).** A level k has k sublevels, by the integer closure number L = 1 … k. Only one counting gives 2, 8, 18, 32 places.
1. **Candidate.** The loop turns from circuit to circuit. A transition closes when the atom is in the same state, and for a turning loop this means two integers at once: L (by direction) and n_r (by distance), k = n_r + L. L ≥ 1: at L = 0 the loop is a straight line through the proton (A-24). L ≤ k: the circle.
2. **Computed.** The sublevel energies differ slightly. On k = 2 the splitting is 10 949.6 MHz against 10 969.1 MHz measured (D-120), −0.18 %. There are k different energies on level k, as in the fine structure. Sublevel L corresponds to j + ½, not to l. The Lamb shift (D-33) is zero here and is not described.
3. **Computed.** Counts of places: variant 1 gives 3, 8, 15, 24; variant 2 gives 3, 11, 23, 39; variant 3 gives 2, 6, 12, 20; variant 4 gives 2, 8, 18, 32, as in the data. Variant 4 was built after the structure of Dirac's levels was noticed; this is disclosed.
4. **Reading.** An ellipse has two ways to cross to the other side (a turn by π around one of two axes, V-102); a circle has one. Projections are half-integer, |m| ≤ L − ½.

**V-509 (candidate; R-190).** The electron's own half is subtracted from the closure number: J = L − ½.
1. In the ground state the loop is a circle (L = 1), and neighbouring loops are turned by π (V-102), so the loop's moment averages to zero over a transition. What remains is the electron's own half (V-499): J = ½ = L − ½.
2. **Computed.** Of three variants, only this one agrees with the data: J = ½ and two states in the ground level; j = ½ and 3/2 and 8 places on level 2. "Added" gives a ground J = 3/2; "both ways" gives 6 states.
3. **Reading.** The half of the electron lies along the loop's moment or against it. These are two ways when L < k (in the data, l = L − 1 and l = L at one j). A circle has one way.

**V-510 (candidate; R-191).** The magnetic factors 2, 2/3, 4/3 follow from the loop and the electron's half.
1. The loop and the electron's half are two motions of one charge, not parts of the atom. The magnetic moment is the area swept by the charge's path; for two motions of different frequency it is the sum of two areas. Along the loop the whole electron moves (factor 1). In the half the charge moves whole but the inertia is half (factor 2).
2. **Reading.** J is conserved (A-154). The loop turns from circuit to circuit, so the loop moment and the half turn around J, and only the part along J acts on the field. The squared length of a moment x is the mean over its 2x + 1 orientations with no privileged direction (A-152): 3·⟨m²⟩ = x(x + 1). This gives 2, 2/3, 4/3, the Landé formula.
3. **Computed.** Against Na, Rb, Cs (D-121): within 0.13 %, which is the electron anomaly. Variants "on one line" and "squared length x²" give zero for P1/2 and are excluded. With g_s = 2(1 + α/2π) (V-361), the P states are within 1σ, except Cs P3/2.

## 4. Periods of the table

**V-511 (candidate; R-192).** Periods 2, 8, 8, 18, 18, 32 come from 2(2ℓ + 1) places filled in the order "k + ℓ, then k".
1. A loop with own moment ℓ on level k has 2(2ℓ + 1) places: 2, 6, 10, 14. The sum over ℓ = 0 … k − 1 is 2k².
2. **Computed.** A new period starts when the atom takes a place on a level above all previous ones. Against the data (D-122: periods start at Z = 3, 11, 19, 37, 55, 87), only the order "k + ℓ, then k" agrees. This is the Madelung rule. "By level" gives 2, 8, 18, 32; "k + ℓ, then ℓ" and "by the W sublevel L" fail.
3. **Reading.** The reason for the order is the depth of a place. Binding lies only in the layers outside (V-507), so inner electrons hide the nucleus. A loop with small ℓ goes inside and sees more charge, so its place is deeper: 4s fills before 3d.
4. **Open.** Exceptions (Cr, Cu, Pd and others); the seventh period is not checked by data.

**V-512 (candidate; R-193).** Depth is set by the loop's own moment ℓ, not by the closure number L. The S loop is at the proton once per transition.
1. **Reading.** L is the closure number together with the electron's half-turn (the 2:1 rule, A-08): L = ℓ + 1 along, L = ℓ against. The S loop (ℓ = 0) flips every transition (V-102); the change of direction is an exchange at the proton, so once per transition the electron is at the proton.
2. **Computed.** The quantum defects of Na and K (D-123) group by ℓ (spread at most 0.003), not by L (0.46–1.62): "shape by L" is excluded. The hyperfine ratio 1S/2S is 7.99972 in the data; "at the proton once per transition" gives 8, since a transition lasts ∝ k³ (V-506). The deviation is 3·10⁻⁵. "Once per tick" (1) and "once per lagging cycle" (4) are excluded.
3. In a 1/r field the energy depends only on size, so S1/2 and P1/2 of hydrogen have different shapes but one energy, and the fine structure goes by L. In a many-electron atom the field inside is not 1/r: a loop that goes deeper is deeper in energy.
4. **Open.** Whether the fine structure through ℓ and the half gives the same as R-189 through L; the Lamb shift; the residual 3·10⁻⁵.

## 5. Many-electron atoms: where the outer electron sits

The test: 12 atoms and ions with a closed inner part and one electron outside (D-124). Measured: K and Ca⁺ put the electron in s; Sc²⁺ and Ti³⁺ in d; the same in the Kr and Xe rows; Ce³⁺ in f. These are the starts of periods and the entry of d and f. All counts below had their rules committed before the run.

**V-513 (computed; R-194, R-195).** A smoothed model from W positions (the other electrons as a cloud of places, the field by layers) is the Thomas–Fermi equation. It gives the order only roughly: s is deepest, d and f enter late, but no variant passes.

**V-514 (computed; R-196, R-197).** Inner electrons as loops of their own places (charge by time on the loop, spherical shells, field by layers, self-consistent). The outer place is right in 8–9 of 12. The entry of d and f is bracketed between variants of the loop moment: with ℓ + ½ it is one step late in all three rows, with ℓ one step early, with √(ℓ(ℓ + 1)) 9 of 12 and still late.

**A-158 (author).** A loop can pass through a zone where its energy does not allow it, and be in both parts of the well, by symmetry.

**V-515 (computed; R-198).** With the pass-through, p and d loops go inside (the K 3d quantum defect is 0.135 against 0.146 measured, before 0), but the outer places do not change: still 8–9 of 12.

**V-516 (computed; R-199; the wave is a model bridge).** The shortfall is not in how the charge of the inner loops lies.
1. The S loops near the centre lie almost as the official wave puts them (K: 0.68 of the 1s charge inside 0.1 Bohr radius by time, 0.71 by the wave). Replacing them by the wave removes only 5–6 % of the s shortfall; replacing all inner loops, 23–37 %.
2. The official wave count without exchange misses in the same way: ionization energies 13–32 % low, d and f one step late in Sc²⁺, Y²⁺, La²⁺, Ce³⁺. So the shortfall is not a feature of W loops.
3. The loop moment compared with the wave at one field: s goes with ℓ + ½, p with √(ℓ(ℓ + 1)), d with none of them.

**V-517 (computed; R-200; Hartree–Fock is a model bridge).** Exchange puts the outer electron in the right place in all 12 atoms and ions and removes more than half of the s shortfall.
1. Without exchange the wave misses 4 of 12 (Sc²⁺, Y²⁺, La²⁺, Ce³⁺: d and f one step late). With exchange it misses none.
2. Exchange lowers d and f more than s. The d depth is 1.05–1.37 of the data with exchange, against 1.34–4.83 without; the s depth is 1.05–1.18, against 1.17–1.34. Ionization energies are 2.6–14 % below the data.
3. So what was missing both in W loops (V-514, V-515) and in the wave without exchange (V-516) is exchange. In official theory, electrons of the same direction (spin) avoid each other, so the outer electron is repelled less by inner electrons of its own direction and sits deeper.
4. **Open.** What stands in place of exchange in W: how a loop feels other loops of the same direction. This needs a postulate; it is not derived in W. The remaining 5–18 % of s depth is the inner part adjusting to the outer electron and, in heavy atoms, high-speed corrections near the nucleus; neither is included.

**V-518 (candidate; from A-03, resting on V-38 and V-436; author: «derive it from A-03», 9 December).** Two loops of the same direction do not pass through one cell at one step.
1. Two electrons of the same direction are indistinguishable (A-31): "the first at x₁, the second at x₂" and the swapped arrangement are one arrangement with one weight.
2. The sign. A swap is an exchange, and an exchange is a shift by half a cycle, e^{iπ} = −1 (V-40, from A-03). For distant electrons a swap is a rotation by 2π (V-38, candidate), and after one cycle the orientation does not return (the 2:1 rule, A-08), again −1. So the sum of the pair's continuations changes sign: Σ(x₂, x₁) = −Σ(x₁, x₂).
3. In one cell at one step Σ = −Σ, so Σ = 0. Where Σ = 0, the continuations demand opposite sides from one act, a contradiction (A-03: the side is a property of the act; V-436). The one consistent path (A-42) does not lead there.
4. Σ changes smoothly, over λ = h/p, so near coincidence it is small too: the weight |Σ|² grows as the square of the distance. Electrons of the same direction avoid each other over the size of the loop, not one cell. This is what official theory calls exchange. Electrons of different directions are not limited.
5. Two electrons of the same direction on one loop (one state) would give Σ = 0 everywhere. So one state holds at most one electron of each direction, two in all: the rule "one place, one state" (V-508, V-511) now has a basis in A-03.
6. A photon has no particle closure and no 2:1 rule (A-19), so a swap does not change the sign, and any number of photons can share a state (V-477).
7. R-200 used the simplest Σ that obeys point 2 (the swapped product of single-electron loops), so its exchange term is point 4, not something added from outside. Its result (12 of 12, 58 % of the s shortfall removed) is what points 2–4 give, on one condition: the single-electron continuations in the field are taken from the wave (bridge). **Open:** the remaining 5–18 % of s depth.

**V-519 (candidate; from V-436 and A-04; author: «derive the form», 9 December).** The form of one electron's continuations in the field of the atom is the stationary Schrödinger equation, so the wave in R-199 and R-200 is W's own continuations, not a bridge.
1. The sum of continuations in a cell, Σ, is a shift in the plane of the loop: a number with a size and an angle (the place in the cycle, V-40).
2. Continuations go from a cell to its neighbours, layer by layer, linearly (A-32, A-64, A-35). The atom closes at every step (A-154), so the pattern repeats and only the place in the cycle turns, by E/ħ per unit time (A-04).
3. Where p is the same, the place in the cycle makes a full turn over λ = h/p (A-04) in any direction: no direction is privileged (A-152).
4. (Mathematics.) A linear rule between neighbours that is the same in all directions, whose running pattern has length h/p, gives ∇²Σ + (p/ħ)²Σ = 0 for a pattern smooth on the step. Corrections are of order (step/λ)², about 10⁻⁴⁹ for an electron in an atom: discreteness does not show at this size.
5. In the atom p changes from place to place as for the loops: the reserve of change per step splits into transfer and internal change by squares (A-39), and the binding −α/r lies in the medium (V-507). At low speed p²/2m = E − V: the stationary Schrödinger equation. Where p² < 0 the pattern falls off but not to zero, so passing through the forbidden zone (A-158) comes by itself. The pattern does not run off to infinity, which gives the levels; for hydrogen −13.6/k² eV, as for the loops (V-506).
6. W loops are the rays of this pattern where p changes little over λ; the loop closure ∫p dr = π(n_r + γ) is its limit. Loops and wave are one thing at two levels of detail; where they differ (near the center, V-516), the full pattern is more exact.
7. With V-518, R-200 is a W count, not a bridge: the outer electron in place in 12 of 12, 58 % of the s shortfall removed, ionization energies 2.6–14 % below the data. By A-157 this repeats Schrödinger's own route from de Broglie waves; the W explanation is the continuations of loops.
8. **Open:** the remaining 5–18 % of s depth: the exact A-39 instead of low speed (a correction near the nucleus, needed in heavy atoms such as Cs and Ba⁺; the electron's own half, V-509, is not in this equation) and the consistency of a pair beyond the simplest form (whole ≠ sum, A-107).

**V-520 (computed; R-201; author: «yes, compute», 9 December).** The speed correction near the nucleus, the exact A-39 together with the electron's own half, closes 41 % of the remaining s shortfall in heavy atoms.
1. The mean s depth ratio minus 1 over 13 systems goes from 0.095 to 0.068; in heavy atoms (Cs, Ba⁺, La²⁺, Ce³⁺) from 0.128 to 0.075. The Cs ionization energy goes from 27 000 to 28 182 cm⁻¹ (data 31 406).
2. A-39 alone, without the own half, shifts s 2.4 times more and overshoots in La²⁺ and Ce³⁺. The near-nucleus term from the own half cancels more than half of it, as for loops in hydrogen (V-508). The form of the two extra terms for a non-Coulomb field is taken from official theory (bridge); their size was checked on hydrogen against W loops (2P3/2 − 2P1/2 = 10 949.3 MHz).
3. The outer place is right in 12 of 12 in all variants; in Ba⁺ the 6s–5d gap grows from 2193 to 3596 cm⁻¹ (data 4874).
4. The remainder now follows the charge: largest in neutral atoms (Cs 1.128, Rb 1.114, K 1.102, Na 1.054), 1.07 for +1 ions, 1.05 for +2, 1.04 for +3. The weaker the outer electron is bound, the more the inner part adjusting to it matters: a pair beyond the simplest form (whole ≠ sum, A-107).
5. **Open:** in La²⁺ 4f lies 12 738 cm⁻¹ above 5d (data 7195); the correction does not change this. The inner part was not corrected; its contraction in heavy atoms is not included.

**V-521 (candidate; from A-107 and A-154; author: «derive it», 9 December).** The inner part adjusts to the outer electron: the inner loops close at every step with the outer electron where it is now, not spread over its average weight. So the inner part moves away from it and screens the nucleus less, which adds binding −α_d/(2r⁴) outside the inner part.
1. An atom with an outer electron is one system (A-107, A-153): the inner part in it is not the inner part alone (the ion). R-200 and R-201 took the inner part alone, found without the outer electron and fixed: that is the "sum" ion + electron. What is missing is the difference.
2. The atom closes at every step (A-154). At each step the form of the outer electron is in one place; only its continuations spread over the weight |Σ|² (V-436). Each inner loop closes where its continuations agree in the field of that step, and in it the outer electron stands at its place. So the inner part feels a point charge at the place of the outer electron.
3. The average weight of an s electron is spherical: its field at the inner part has no direction and cannot push it sideways. That is why R-200 has no such shift at all. A point charge at distance r gives a field 1/r² at the inner part: its charge, of the same sign, moves away, while the nucleus hardly moves. Near the outer electron the inner part screens the nucleus less: extra attraction.
4. The inner loops are faster than the outer one (frequency |ε|/ħ is 5–10 times higher in the outer layers of the inner part, thousands of times in the deep ones), so the inner part re-closes while the outer electron moves a little. The extra term depends only on where the outer electron is: V(r).
5. The shift is proportional to the field (continuations add linearly), the energy is second order and negative. Outside the inner part V = −α_d/(2r⁴) − …, where α_d, how easily the inner part shifts, comes from the inner loops themselves (V-519): nothing to fit. Inside, the term is finite and is computed from the same loops.
6. (Reading.) The remainder of V-520 follows the charge, largest in neutral atoms: there the outer electron is bound weakly, and the term is a larger share of its depth. To be checked by the calculation.
7. **Open.** Where the outer electron passes through the inner part, the inner part cannot follow fully, so "it always follows" gives too much there; exchange of the outer electron with the shifted inner part is the next order. Officially this is called core polarization; the W explanation is closure at every step with the form in one place.

**V-522 (computed; R-202; author: «yes, compute», 9 December).** "The inner part always follows" (V-521 point 4) holds outside the inner part and overshoots inside it: the deeper the outer electron enters, the more it overshoots. Rules and expectation were committed before the run.
1. Outside: for states that hardly enter the inner part (4f in K, Rb, Cs, Ca⁺, Sr⁺, Sc²⁺; 3d in Na), the adjustment removes 75–90 % of the remainder (Cs 4f −70 → −12 cm⁻¹, Sc²⁺ 4f −773 → −79). The variant without self-consistency gives slightly too much; the data lie between the two.
2. The added term as a share of s depth falls with charge: neutral 0.127, +1 0.101, +2 0.080, +3 0.067. The reading of V-521 point 6 holds.
3. Inside: the mean s depth ratio minus 1 goes from +0.068 to −0.032, and all 13 s levels are now deeper than the data (Na 0.986 … Cs 0.940). By the rule set before the run this is "closes with overshoot". The added term is 1.3–1.9 times what is missing for s and p, 3–14 times for d, and 8 and 22 times for 4f in La²⁺ and Ce³⁺. The outer place drops from 12 of 12 to 9: in Ca⁺, Ba⁺ and La²⁺ a d or f level falls below the observed lowest one.
4. (Reading.) The overshoot grows with how deep the electron enters (for s: down a column and with charge, Na 1.28, Cs 1.56, Ce³⁺ 1.88), not with the size of α. The computed α₁ of the inner part is about 30 % below precise official values (Cs⁺ 10.9 against 15.6–15.8); with the right α the overshoot would be larger (the uncoupled variant gives −0.078). This is what V-521 point 7 said before the run: inside the inner part the outer electron moves as fast as the inner ones, so the condition of point 4 does not hold there.
5. **Open.** Incomplete adjustment inside (a delay: the inner part follows the electron's path over the time of its own loop, not its place) and exchange of the shifted inner part in the added field (which would raise α₁). Without these the places are worse than with no adjustment.

**V-523 (candidate; author: «derive it», 9 December).** The delayed adjustment is a joint shift of a pair: the outer electron and an inner loop shift together, and the weight of the shift is divided by the sum of two frequency mismatches, the inner one and the outer one. Without the outer mismatch this is V-521 (a point charge); with it, the term falls inside the inner part.
1. The outer electron and an inner one are a pair: counting goes by pairs of places with a common Σ(x₁, x₂), not by a product (V-436 point 9; whole ≠ sum, A-107). R-200 took the simplest Σ, the swapped product; V-521 took the product with the inner part adjusted to a point. Both are limits of the common Σ of the pair.
2. The continuations of each of the two obey the stationary equation (V-519); they are linked by the Coulomb link 1/r₁₂ (V-234). The common Σ of the pair obeys the same equation for two places with this link.
3. In the link: Σ = Σ₀ + Σ₁ + …, where Σ₀ is the determinant of R-200 and Σ₁ is the joint shifts: the outer electron from its place v to n, the inner one from a to a free m. The weight of a shift is the link ⟨nm|1/r₁₂|va⟩ divided by (ε_n − ε_v) + (ε_m − ε_a): both loops are off their own frequency during the shift (A-04, E = ħω). The energy is second order and negative.
4. If the outer mismatch is dropped ("the inner loops are much faster", V-521 point 4), the sum over all places n gathers the outer electron into a point, and the energy is ⟨v|V(r)|v⟩ with V(r) of R-202 (uncoupled, all k), up to occupied places. V-521 is a limit of the joint shift, not a different effect.
5. ε_n − ε_v is how much the outer electron must change its frequency for its form to stand at a place. To stand in a region of size d it needs continuations with λ ≲ d, so the mismatch is about h²/(2m·d²). Outside the inner part d is about the distance to it, the mismatch is small and the point charge holds (V-522 point 1). Inside, d is the size of a shell of the inner part, the outer mismatch is as large as the inner one, the denominator grows two times or more and the term falls. Expected: s and p change little, d and f, which enter deeper, change a lot; the places should come back.
6. (Reading.) This is the delay: over the time of its own loop the inner part sees not the place of the outer electron but a piece of its path. Outside, the electron hardly moves in that time: a point. Inside, it moves as fast as the inner ones and crosses the shell; averaged over the path it has almost no direction (V-521 point 3), so the shift is smaller.
7. Two terms of the same order need no new positions: (a) the swapped term, a joint shift with the two same-direction electrons swapped, sign −1 (V-518), which is the "exchange with the shifted inner part" of V-521 point 7; (b) the occupied place: the inner part also makes pair shifts on its own, and those that would go through the place of the outer electron are now forbidden (V-518 point 5), so the binding is slightly weaker.
8. **Open.** The shifted inner part itself shifts other inner loops (screening, the self-consistent variant of R-202): the next order. Officially the whole of points 3–7 is second-order many-body perturbation theory (the Brueckner correction); the W explanation is the joint shift of a pair with a common Σ. The count is next, with rules before the run.

**V-524 (computed; R-203; author: «yes, compute», 9 December).** The joint shift of a pair with the delay (V-523) closes the remaining s depth: the mean s depth ratio minus 1 over 13 systems is −0.010, all within 0.980–1.007; the outer place is right in 11 of 12. Rules and expectation were committed before the run; the method checks (angular factors, and the point limit reproducing R-202 to 0.15–0.17 %) are recorded in them.
1. s: from +0.068 (R-201) to −0.010 (the point limit without the delay gives −0.040; R-202 gave −0.032). By the rule set before the run: "the delay closes the remainder". Ionization energies of the alkali atoms and +1 ions are now within −0.5 … +1.7 % of the data (R-200: 2.6–14 % low): Na 41 243 (41 449), Cs 31 779 (31 406), Ba⁺ 82 061 (80 686) cm⁻¹.
2. The delay goes as derived in V-523 point 5: the ratio "with delay / point" of the direct term is 0.93 (0.90–0.96) for states that hardly enter the inner part (the list of R-202), so the point is almost right there; 0.71 for s and p; 0.61 (0.53–0.70) for d and f that enter it. Measure 2 as written (all d and f against s and p) gives "no", 0.738 against 0.710, because the d and f group mixes entering and non-entering states; this was named before the results, and the split by the R-202 list was made after the count.
3. Places: 9 (R-202) → 11 of 12. Ca⁺ 3d is above 4s again (12 680 cm⁻¹, data 13 650), Ba⁺ 5d is above 6s again (385, data 4874); in La²⁺, 4f falls 19 596 cm⁻¹ below 5d (data: 7195 above).
4. The swapped term reduces the direct one by 14 % on average and the occupied place by another 13 % (up to 34 % for d and f); neither needs a new position. The cut in ℓ costs 0.4 % (up to 1.1 %); no resonances.
5. (Reading.) The remainder is in the states that enter deepest: d of the ions are 3–9 % too deep, 4f of La²⁺ and Ce³⁺ 20–30 %. In second order the shift of the inner part does not shift its other loops (V-523 point 8); this screening weakens the binding where the outer electron pulls the inner loops hardest, that is, for d and f.
6. **Open.** Screening (the next order); the order of 4f and 5d in La²⁺. Found after the run: for the most diffuse loop, 4f of K, Rb and Cs, the full eigen-decomposition is slightly inaccurate (95 cm⁻¹); this does not affect the measures.

**V-525 (candidate; author: «derive it», 9 December).** Screening is a chain of shifts of one inner part: a shifted inner loop changes the field for the others, they shift too, and the link between the outer electron and the inner part is the sum of the chain, not 1/r₁₂. Each link of the chain has a swapped term (a shifted electron does not act on itself) and a pair "shifted loop + the place it left".
1. The inner part is one system (A-107). Shifting loop a to m changes its field everywhere; the other loops feel it at the same step (A-154) and shift too, and their shift acts on a and on the outer electron. So the joint shift is of the outer electron with the whole inner part; the second order (V-523, R-203) takes only the first link.
2. Shifts add linearly (A-35), so the chain is a series: W = V + VΠV + … = V(1 − ΠV)⁻¹, where Π is how the inner part shifts at the frequency of the joint shift (with the two mismatches of V-523). At zero frequency and far away this is the self-consistent variant of R-202.
3. The inner part moves away from the field, and its added field inside opposes the field of the outer electron, so the link is weaker. The stronger the field (d and f entering deep), the stronger the weakening; the second order lacks it, so d and f come out too deep there.
4. Each link has a swapped term: in the field made by the shifted inner part, the share of the shifted electron itself is cancelled by the swap (sign −1, V-518). Without it the chain screens too much: in R-202 the self-consistent variant with the direct part only gave α₁ 30 % below precise values.
5. The shifted loop and the place it left are a pair: the electron moved to m is attracted to the empty place in a. In second order m is a place in the field of the full inner part; with the pair, the shift costs less and the inner part shifts more easily. Points 4–5 act against point 3.
6. (Reading.) Which wins for s is for the count to decide, with a check by independent data: the same chain gives α₁ of the inner parts, which is measured from spectra. After R-203 the directions of the s remainder and of α₁ (uncoupled) agree in all four alkali atoms: Na 3s is too shallow (1.007) and α₁ of Na⁺ is low (0.83 against 1.00); Cs 6s is too deep (0.987) and α₁ of Cs⁺ is high (17.2 against 15.6–15.8); K and Rb are in between. If the chain brings α₁ to the measured values, s should move towards 1 from both sides, with nothing fitted.
7. **Open.** Beyond the chain, the outer electron and the shifted inner one interact repeatedly (ladder), and the outer loop is not recomputed. Officially points 2–5 are the screened Coulomb interaction (random-phase approximation), exchange in it (time-dependent Hartree–Fock) and the particle–hole interaction; the W explanation is a chain of shifts of one inner part, an electron not acting on itself, and the pair "shifted loop + empty place". The count goes in two steps: first α₁ with the chain, against measured values; then the second order with W instead of 1/r₁₂.

**V-526 (computed, 9 December; rules before the run).** Step (a) of V-525: the same chain gives the dipole polarizability α₁ of the inner parts, which is measured from Rydberg levels. With the chain and the swapped term: Na⁺ 0.945 (measured 1.0015), K⁺ 5.460 (5.47), Ca²⁺ 3.261 (3.26), Rb⁺ 9.14 (9.0), Cs⁺ 16.12 (15.644); mean deviation 2.1 % (without the chain 6.9 %, the chain without the swapped term 30 %). By the rule written before the run: "the chain gives α₁"; the direction (V-525 point 6) is right in 4 of 4. The swapped term is required: without it α₁ is 25–35 % too low. With it the program reproduces the official calculation of the same kind (RRPA) within 0.2 % for He, Ne, Ar, Na⁺, K⁺, Ca²⁺; heavy ions come out 0.7–2.9 % higher, because RRPA includes the speed correction and this count does not. Found after the count (a reading): the second order of V-524 uses the inner response without the chain; the chain changes that response in the same direction as the V-524 remainder (Na⁺ +13 %, Cs⁺ −6.5 %, ions −3.5…−14 %, most for La³⁺ and Ce⁴⁺, where the d and 4f remainder is largest). Step (b), the second order with the screened link, is open.

**V-527 (computed, 9 December; rules before the run).** Step (b) of V-525: the second order of V-524, with the link between the outer electron and the inner part going through the chain. The inner part responds by its own collective oscillations instead of single loop-to-place pairs. Without the chain the program reproduces V-524 to 10⁻¹⁵, and with it the sum rule gives exactly the number of electrons. s depth, data / model, all 13 systems: 0.992–1.005, mean |s − 1| 0.004 (V-524: 0.011). By the rule written before the run, this is "closes s within 1 %"; the expectation was "better", with 1 % on the border. The p places, which were not in the measures, close too: 0.995–1.004. For d and f the chain removes about a sixth of the remainder (mean 0.087 → 0.072, "reduces", as expected): d of the ions 0.918–0.978, 4f La²⁺ 0.757, Ce³⁺ 0.839. Places stay 11 of 12 (La²⁺ wrong). Disclosed: after the method check the cut of the chain was changed from the place energy to the level difference of the pair, because the old cut did not converge for 4f; and one resonance appeared (Ce³⁺ 6p, outside the measures). Reading after the count: for states that pass through the inner part (s, p), the second order with the chain is all the adjustment needed. The remainder sits with states that live inside it (d of ions, deep 4f). In deep 4f most of the change is the inner part breathing as a whole (k = 0). For d, the chain weakens the direct term by 8–11 %, but the occupied-place term with the chain deepens and cancels 64–82 % of that. For 4f that does not enter the inner part, the chain overshoots (Ba⁺ 0.999 → 1.126 on a small non-hydrogenic part). Candidates for the d and deep 4f remainder: repeated interaction of the outer and shifted inner electron (ladder, V-525 point 7), the outer loop not recomputed, and the speed correction of inner loops. Officially this count is the screened second order (the polarization part of the self-energy with RPA including exchange).

**V-528 (candidate; author: «derive it», 9 December).** The speed correction (exact A-39 together with the electron's own half) applies to every loop, not only to the outer one. In V-520 it was put only on the outer electron. Inner loops of heavy atoms pass the nucleus often and fast: for 1s, (v/c)² ≈ (Zα)², which is 0.006 for Na and 0.16 for Cs. The form is the same as in K2: exact A-39 plus the near-nucleus term from the electron's own half. In a filled shell the moment term cancels: the own half points along the loop's moment on 2ℓ + 2 places and against it on 2ℓ, with weights ℓ/2 and −(ℓ + 1)/2, so the sum is zero, and at first order it does not change the shape of the inner part. The inner part is one system (A-107): the correction of each loop shifts that loop and changes the field for the others. This is the same chain as in V-525, at zero frequency and rank k = 0, so the inner part "breathes" as a whole. The outer electron then feels the rebuilt inner part, at first order through its direct and swapped field. Consequences: inner s and p loops contract and cover the nucleus more, so outer d and deep 4f, which sit inside the inner part, become shallower; outer s and p become shallower too, partly cancelling K2. The effect grows with the nuclear charge as (Zα)², so at the same ion charge 3d < 4d < 5d. This is how the d remainder of V-527 runs (3d 2–3 %, 4d 3–5 %, 5d 5–8 %), a pattern noticed after that count. Checks after the count, with no fitting: α₁ of Cs⁺ against the measured value and RRPA; the d remainder should drop more for 5d than for 3d, and what stays even across rows is not from here (ladder); s of heavy ions (0.992–0.995) should move toward 1 and s of Rb and Cs (1.004) away from 1, which is a risk for V-527; the order of 4f and 5d in La²⁺. Officially this is the indirect relativistic effect (core contraction; Dirac–Fock versus Hartree–Fock).

**V-529 (computed, 10 December; rules before the run).** The count of V-528. Each inner loop gets the same two speed terms as K2, and the inner part is solved again as a whole with them; the outer electron feels the rebuilt inner part through its direct and swapped field. Only the first order is taken (a central difference in the strength of the correction). The method check matched K2 to 10⁻¹², and the results changed by at most 0.6 % between the set limits 2000 and 5000. Rebuilding the inner part as a whole gives a shift 1.3–2.4 times smaller than one step in the old field (whole ≠ sum, A-107). d and f depth, data / model: 3d of Ca⁺, Sc²⁺, Ti³⁺ 0.988–0.992; 4d of Sr⁺, Y²⁺, Zr³⁺ 0.986–0.993; 5d of Ba⁺, La²⁺, Ce³⁺ 0.979–0.990; 4f La²⁺ 0.970, Ce³⁺ 0.983. The mean remainder is 0.014 (V-527: 0.072). By the rule written before the run this is "closes d and f within 3 %". La²⁺ 4f (0.9701) is right at the border of the rule. The expectation was only "reduces": the effect is 2–5 times stronger than expected, because compact d and 4f sit inside the inner part, where its field changes most. The shift grows by rows as derived (5d > 4d > 3d), and the d remainder is now nearly even across rows (1.0 / 1.1 / 1.5 %). All 12 lowest places now match the data. In La²⁺, 5d is lowest and 4f lies 6131 cm⁻¹ above it (data 7195). Core α₁ against measured values: mean 2.1 % → 1.4 %, with Cs⁺ +0.3 % (was +3.0 %). Against RRPA (bridge) all seven ions are within 0.7 %, which reproduces the official result (A-157). The risk named in V-528 came true. s of heavy ions moved to 1 or slightly past it (Ba⁺ 1.007), but s of neutral Rb and Cs moved away from 1 (1.009 and 1.017), and p of heavy atoms reached 1.014. So the mean s remainder is "not better" (0.0043), and the s closure of V-527 was partly a cancellation of two missing terms. What is still missing should make s and p of heavy neutral atoms 1–1.7 % deeper. Candidates are the second order and the chain on the rebuilt inner part, and the moment term at second order (V-528 point 7). Weak point: this is first order only; for deep 4f the shift is 15–22 % of the depth, and the next order is not checked.

## What is W's own here

- The level number is an integer because the atom closes at every step (A-154).
- The binding is in the medium around the atom, by the Gauss layers (V-507), not by a potential put in.
- The atom's moment J = L − ½: the electron's own half is subtracted (V-509).
- The magnetic factors come from two motions of one charge and rotation around J with no privileged direction (V-510).
- Depth is set by ℓ, and the S loop meets the proton once per transition, which gives the hyperfine ratio 8 (V-512).
- Exchange is the sign of a swap of two same-direction electrons, a half-cycle shift from A-03 (V-518); the wave is the continuations of loops, and loops are its rays (V-519).

The numbers repeat Bohr, Sommerfeld, Dirac, Landé and Madelung. By A-157 this is a plus. All agreements were found with the answer known, so they are candidates.

## Open

- The Lamb shift and the residual 3·10⁻⁵ in the hyperfine ratio.
- Why a closed inner part carries no moment.
- Exceptions to the filling order (Cr, Cu, Pd); the seventh period.
- In many-electron atoms: exchange (V-518) and the form of continuations (V-519) now have W readings, both candidates; the speed correction near the nucleus is counted (V-520: mean s ratio minus 1 down to 0.068); the remainder, largest in neutral atoms, is the inner part adjusting to the outer electron (V-521, candidate). Counted (V-522): right outside the inner part, too much inside it. The delay inside is derived as a joint shift of a pair with two frequency mismatches (V-523, candidate) and counted (V-524): the s remainder is closed (mean −0.010), places 11 of 12. Screening, which d and f still need (3–30 % too deep), is derived as a chain of shifts of one inner part (V-525, candidate); its first step, α₁ of the inner parts, is counted (V-526: 2.1 % from measured); the second order with the screened link is counted (V-527: s and p within 1 %; d and f remainder reduced by a sixth). Open: the d remainder (2–8 %) and deep 4f (16–24 %), La²⁺, the ladder. The speed correction of inner loops, whose effect grows with nuclear charge as the d remainder does, is derived (V-528, candidate) and counted (V-529): d and f within 3 %, places 12 of 12, core α₁ 1.4 % from measured; but s of neutral Rb and Cs are now 0.9 % and 1.7 % too shallow, so the s closure of V-527 was partly a cancellation. Open: s and p of heavy neutral atoms; the second order on the rebuilt inner part; the even d remainder of about 1 % (ladder).

## Programs

All in [`alpha/`](../alpha), with rules (`*_rules_*.md`, committed before the run) and output (`*_output.txt`): `atom_configs`, `atom_cycle`, `atom_levels`, `atom_moment`, `atom_link`, `atom_places`, `atom_half`, `atom_g`, `atom_periods`, `atom_depth`, `atom_fill`, `atom_fill2`, `atom_shells`, `atom_shells2`, `atom_through`, `atom_ratio2`, `atom_center`, `atom_exchange`, `atom_relat`, `atom_polar`, `atom_delay`, `atom_screen`, `atom_screen2`, `atom_speed`.

## Sources

- C. G. Parthey et al., PRL 107, 203001 (2011), arXiv:1107.3101 (hydrogen 1S–2S)
- NIST Atomic Spectra Database, version 5.12 (Kramida, Ralchenko, Reader and NIST ASD Team, 2024): levels and ionization energies
- D. A. Steck, *Sodium, Rubidium 87, Cesium D Line Data*, revision 2.3.4 (2025), steck.us/alkalidata (g_J factors)
- N. Kolachevsky et al., PRL 102, 213002 (2009), arXiv:0812.3509 (hydrogen 2S hyperfine)
- Fine structure of hydrogen 2P by level crossing, Phys. Rev. A (1972)
- Fully relativistic coupled-cluster static dipole polarizabilities of the positively charged alkali ions from Li⁺ to 119⁺, J. Chem. Phys. (2002); Electric dipole polarizabilities of alkali metal ions from perturbed relativistic coupled-cluster theory, arXiv:1212.5910 (α₁ of Na⁺ … Cs⁺, used only as a reference for V-522)
- J. Mitroy, M. S. Safronova, C. W. Clark, Theory and applications of atomic and ionic polarizabilities, J. Phys. B 43 (2010) 202001, arXiv:1004.3567, Table IV (measured α₁ of the inner parts, D-125; RRPA values used only as a reference for V-526)
