import Mathlib.Combinatorics.SimpleGraph.Clique
import Mathlib.Data.Finset.Powerset
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.ComputeDegree

namespace Corona
open Polynomial

/-!
# An eight-vertex counterexample to Levit and Mandrescu, Conjecture 6.2

* The two parts are 0,...,3 and 4,...,7. Omit 04, 05, 16 and 17.
* Compute all independent-set counts by kernel reduction.
* Exhibit four distinct real zeros after adding X.
* Apply Vieta's formula to exclude splitting before adding X.

The formal statement concerns the witness. Order minimality and the graph
census are separate results in the accompanying paper and Python check.
-/

/-- Edges directed from the first part to the second part. -/
def edge (i j : Fin 8) : Prop :=
  i < 4 ∧ 4 ≤ j ∧ (i ≠ 0 ∨ 6 ≤ j) ∧ (i ≠ 1 ∨ j < 6)

instance (i j : Fin 8) : Decidable (edge i j) := by unfold edge; infer_instance

def H : SimpleGraph (Fin 8) where
  Adj i j := edge i j ∨ edge j i
  symm := ⟨fun _ _ h => Or.symm h⟩
  loopless := ⟨by decide⟩

instance : DecidableRel H.Adj := fun i j => (inferInstance : Decidable (edge i j ∨ edge j i))

/-- Number of independent k-sets, using the library graph predicate. -/
def countsAt {V : Type} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] (k : ℕ) : ℕ :=
  ((Finset.univ.powersetCard k : Finset (Finset V)).filter
    fun A : Finset V => G.IsIndepSet (A : Set V)).card

abbrev s := countsAt H

set_option maxHeartbeats 2000000 in
theorem counts : (List.range 9).map s = [1, 8, 16, 10, 2, 0, 0, 0, 0] := by
  decide +kernel

noncomputable section

def F : ℝ[X] := 1 + 8 * X + 16 * X^2 + 10 * X^3 + 2 * X^4

def C₃ (x : ℝ) : ℝ := 2*x^3 + 8*x^2 + 8*x + 1

theorem cone_eval (x : ℝ) : eval x (F + X) = (x+1) * C₃ x := by
  simp [F, C₃]
  ring

theorem cone_splits :
    (F + X).Splits ∧ (F + X).roots.toFinset.card = 4 := by
  have hd : (F + X).natDegree = 4 := by unfold F; compute_degree!
  have hn : F + X ≠ 0 := by
    intro hz
    simp [hz] at hd
  have hc : Continuous C₃ := by unfold C₃; fun_prop
  obtain ⟨a, ⟨ha, ha'⟩, ha₀⟩ := intermediate_value_Ioo
    (show (-3:ℝ) ≤ -2 by norm_num) hc.continuousOn
    (show 0 ∈ Set.Ioo (C₃ (-3)) (C₃ (-2)) by norm_num [C₃])
  obtain ⟨b, ⟨hb, hb'⟩, hb₀⟩ := intermediate_value_Ioo'
    (show (-2:ℝ) ≤ -1 by norm_num) hc.continuousOn
    (show 0 ∈ Set.Ioo (C₃ (-1)) (C₃ (-2)) by norm_num [C₃])
  obtain ⟨c, ⟨hc₁, hc₂⟩, hc₀⟩ := intermediate_value_Ioo
    (show (-1:ℝ) ≤ 0 by norm_num) hc.continuousOn
    (show 0 ∈ Set.Ioo (C₃ (-1)) (C₃ 0) by norm_num [C₃])
  classical
  let S : Finset ℝ := {a, b, -1, c}
  have hcard : S.card = 4 := by
    have hab : a ≠ b := by linarith
    have hac : a ≠ c := by linarith
    have hbc : b ≠ c := by linarith
    have ha1 : a ≠ -1 := by linarith
    have hb1 : b ≠ -1 := by linarith
    have hc1 : -1 ≠ c := by linarith
    simp [S, hab, hac, hbc, ha1, hb1, hc1]
  have hsub : S ⊆ (F + X).roots.toFinset := by
    intro x hx
    rw [Multiset.mem_toFinset, mem_roots hn, IsRoot.def, cone_eval]
    simp only [S, Finset.mem_insert, Finset.mem_singleton] at hx
    rcases hx with rfl | rfl | rfl | rfl <;> simp [ha₀, hb₀, hc₀]
  have hl := Finset.card_le_card hsub
  rw [hcard] at hl
  have hm := Multiset.toFinset_card_le (F + X).roots
  have hu := card_roots' (F + X)
  rw [hd] at hu
  rw [splits_iff_card_roots, hd]
  exact ⟨le_antisymm hu (hl.trans hm), le_antisymm (hm.trans hu) hl⟩

theorem base_nonsplit : ¬ F.Splits := by
  intro h
  have hd : F.natDegree = 4 := by unfold F; compute_degree!
  have hn : F ≠ 0 := by
    intro hz
    simp [hz] at hd
  have hroot (a : ℝ) (ha : a ∈ F.roots) : -1 < a := by
    by_contra! ha'
    have hz := (mem_roots hn).mp ha
    rw [IsRoot.def, show eval a F = 1 + 2*a*(a+1)*(a+2)^2 by simp [F]; ring] at hz
    have hp : 0 ≤ 2*a*(a+1)*(a+2)^2 :=
      mul_nonneg (mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)) (sq_nonneg _)
    linarith
  have hcard : F.roots.card = 4 := h.natDegree_eq_card_roots.symm.trans hd
  have hne : F.roots ≠ ∅ := by
    intro hz
    simp [hz] at hcard
  have hs := Multiset.sum_lt_sum_of_nonempty (f := fun _ : ℝ => -1)
    (g := fun a => a) hne hroot
  simp [hcard] at hs
  have he := h.nextCoeff_eq_neg_sum_roots_mul_leadingCoeff
  have h₃ : F.nextCoeff = 10 := by
    simp [nextCoeff, hd]
    norm_num [F, coeff_add, coeff_ofNat_mul, coeff_X_pow, coeff_one, coeff_X]
  have h₄ : F.leadingCoeff = 2 := by
    rw [leadingCoeff, hd]
    norm_num [F, coeff_add, coeff_ofNat_mul, coeff_X_pow, coeff_one, coeff_X]
  rw [h₃, h₄] at he
  linarith

/-- The full independence polynomial, including the empty independent set. -/
def independence {V : Type} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] : ℝ[X] :=
  ∑ k ∈ Finset.range (Fintype.card V + 1), (countsAt G k : ℝ[X]) * X^k

theorem poly_H : independence H = F := by
  have h := counts
  simp only [List.range_succ, List.range_zero, List.map_cons, List.map_nil,
    List.nil_append, List.cons_append, List.cons.injEq, and_true] at h
  rcases h with ⟨h0,h1,h2,h3,h4,h5,h6,h7,h8⟩
  change ∑ k ∈ Finset.range 9, (s k : ℝ[X]) * X^k = F
  norm_num [Finset.sum_range_succ, h0, h1, h2, h3, h4, h5, h6, h7, h8, F]

/-- The implication in Conjecture 6.2 fails even for a cone with simple roots. -/
theorem counterexample :
    ∃ G : SimpleGraph (Fin 8), ∃ _ : DecidableRel G.Adj,
      (independence G + X).Splits ∧
      (independence G + X).roots.toFinset.card = 4 ∧ ¬ (independence G).Splits := by
  refine ⟨H, inferInstance, ?_⟩
  rw [poly_H]
  exact ⟨cone_splits.1, cone_splits.2, base_nonsplit⟩

#print axioms counterexample
end
end Corona
