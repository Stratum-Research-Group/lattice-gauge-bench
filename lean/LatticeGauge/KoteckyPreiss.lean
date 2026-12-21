/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib

/-!
# Abstract Kotecký–Preiss Cluster Expansion Theorem

This module formalizes the Kotecký–Preiss theorem (1986) for an abstract finite
polymer system `(γ, incompat, w, a)` with optional decay weight `d : γ → ℝ`,
with no lattice geometry, no `SU(2)`, and no Haar measure.

## Main Definitions
- `PolymerSystem γ`: a polymer type `γ` with a symmetric, reflexive incompatibility
  relation `incompat`, real weight `w : γ → ℝ`, and non-negative size `a : γ → ℝ`.
- `KPCriterion P d`: for every `x : γ`,
  `∑ y with incompat x y, |w y| * exp (a y + d y) ≤ a x`.
- `ursellGraph G`: the Ursell weight `∑ H ≤ G connected, (-1) ^ |E(H)|`.
- `clusterTerm P d n x`: the `n`-th order pinned cluster term at polymer `x`.

## Main Theorems
- `penrose_ineq`: for any simple graph `G` on `Fin (n + 1)`,
  `|ursellGraph G| ≤ (spanningTrees G).card`.
- `treeSum_le_exp_a`: under `KPCriterion P d`, every truncated tree sum is bounded
  by `exp (a x)`.
- `kotecky_preiss_decay_bound`: under `KPCriterion P d`, the full infinite pinned
  cluster series converges absolutely and satisfies
  `∑ y with incompat x y, |w y| * exp (d y) * (∑' n, clusterTerm P d n y) ≤ a x`.
-/

set_option autoImplicit false
set_option linter.style.haveILetI false

namespace LatticeGauge.KoteckyPreiss

open Finset BigOperators

/-! ### 1. Abstract polymer system and KP criterion -/

/-- An abstract polymer system: a type of polymers with a symmetric, reflexive
    incompatibility relation, a real weight `w`, and a non-negative size `a`. -/
structure PolymerSystem (γ : Type*) where
  /-- Incompatibility relation between polymers. -/
  incompat : γ → γ → Prop
  /-- Decidability of incompatibility. -/
  [decIncompat : DecidableRel incompat]
  /-- Incompatibility is symmetric. -/
  incompat_symm : ∀ ⦃x y : γ⦄, incompat x y → incompat y x
  /-- Every polymer is incompatible with itself. -/
  incompat_refl : ∀ x : γ, incompat x x
  /-- Polymer weight (activity). -/
  w : γ → ℝ
  /-- Polymer size function. -/
  a : γ → ℝ
  /-- Size is non-negative. -/
  a_nonneg : ∀ x, 0 ≤ a x

attribute [instance] PolymerSystem.decIncompat

/-- The Kotecký–Preiss convergence criterion with decay weight `d : γ → ℝ`. -/
def KPCriterion {γ : Type*} [Fintype γ] (P : PolymerSystem γ) (d : γ → ℝ) : Prop :=
  ∀ x : γ, ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
    |P.w y| * Real.exp (P.a y + d y) ≤ P.a x

/-- The incompatibility graph induced by a root polymer `x` and a tuple `f : Fin n → γ`. -/
def incompatGraph {γ : Type*} (P : PolymerSystem γ) {n : ℕ}
    (x : γ) (f : Fin n → γ) : SimpleGraph (Fin (n + 1)) where
  Adj u v := u ≠ v ∧ P.incompat (Fin.cons (α := fun _ => γ) x f u) (Fin.cons (α := fun _ => γ) x f v)
  symm := ⟨fun _ _ h => ⟨h.1.symm, P.incompat_symm h.2⟩⟩
  loopless := ⟨fun _ h => h.1 rfl⟩

instance {γ : Type*} (P : PolymerSystem γ) {n : ℕ} (x : γ) (f : Fin n → γ) :
    DecidableRel (incompatGraph P x f).Adj :=
  fun u v => inferInstanceAs (Decidable (u ≠ v ∧ P.incompat (Fin.cons (α := fun _ => γ) x f u) (Fin.cons (α := fun _ => γ) x f v)))

/-! ### 2. Penrose tree-graph inequality on `SimpleGraph (Fin (n + 1))` -/

section Penrose

variable {n : ℕ}

/-- The finite set of connected spanning subgraphs of `G`. -/
noncomputable def connSubgraphs (G : SimpleGraph (Fin (n + 1))) :
    Finset (SimpleGraph (Fin (n + 1))) :=
  letI : DecidablePred (fun H : SimpleGraph (Fin (n + 1)) => H ≤ G ∧ H.Connected) :=
    Classical.decPred _
  letI : Fintype (SimpleGraph (Fin (n + 1))) := Fintype.ofFinite _
  Finset.univ.filter (fun H => H ≤ G ∧ H.Connected)

/-- The finite set of spanning trees of `G`. -/
noncomputable def spanningTrees (G : SimpleGraph (Fin (n + 1))) :
    Finset (SimpleGraph (Fin (n + 1))) :=
  letI : DecidablePred (fun T : SimpleGraph (Fin (n + 1)) => T ≤ G ∧ T.IsTree) :=
    Classical.decPred _
  letI : Fintype (SimpleGraph (Fin (n + 1))) := Fintype.ofFinite _
  Finset.univ.filter (fun T => T ≤ G ∧ T.IsTree)

/-- The graph-level Ursell weight `∑_{H ≤ G connected} (-1)^{|E(H)|}`. -/
noncomputable def ursellGraph (G : SimpleGraph (Fin (n + 1))) : ℝ :=
  ∑ H ∈ connSubgraphs G,
    letI : Fintype H.edgeSet := Fintype.ofFinite _
    (-1 : ℝ) ^ H.edgeFinset.card

/-- Helper: in any connected graph on `Fin (n + 1)`, every nonzero vertex `v`
    has a neighbor `u` with `H.dist 0 u + 1 = H.dist 0 v`. -/
private lemma exists_pred_neighbor {H : SimpleGraph (Fin (n + 1))} (hH : H.Connected)
    {v : Fin (n + 1)} (hv : v ≠ 0) :
    ∃ u : Fin (n + 1), H.Adj u v ∧ H.dist 0 u + 1 = H.dist 0 v := by
  have hreach : H.Reachable 0 v := hH.preconnected 0 v
  obtain ⟨p, hp⟩ := hreach.exists_walk_length_eq_dist
  cases p with
  | nil => exact absurd rfl hv
  | cons hadj q =>
    let p' := SimpleGraph.Walk.cons hadj q
    have hlen_pos : 0 < p'.length := Nat.succ_pos _
    let w := p'.getVert (p'.length - 1)
    have hstep : H.Adj w v := by
      have h := p'.adj_getVert_succ (i := p'.length - 1) (Nat.sub_lt hlen_pos Nat.one_pos)
      have heq : p'.length - 1 + 1 = p'.length := Nat.sub_add_cancel hlen_pos
      rw [heq, SimpleGraph.Walk.getVert_length] at h
      exact h
    refine ⟨w, hstep, ?_⟩
    have hd_le : H.dist 0 w ≤ p'.length - 1 := by
      let hw := SimpleGraph.Walk.getVert_mem_support p' (p'.length - 1)
      have hlt : (p'.takeUntil w hw).length < p'.length :=
        p'.length_takeUntil_lt_length hw (H.ne_of_adj hstep)
      exact (H.dist_le (p'.takeUntil w hw)).trans (Nat.le_sub_one_of_lt hlt)
    have hd_ge : H.dist 0 v ≤ H.dist 0 w + 1 := by
      calc H.dist 0 v ≤ H.dist 0 w + H.dist w v := hH.dist_triangle
        _ = H.dist 0 w + 1 := by rw [SimpleGraph.dist_eq_one_iff_adj.mpr hstep]
    have hp' : p'.length = H.dist 0 v := hp
    omega

/-- The Penrose parent of a nonzero vertex `v` in a connected graph `H` on `Fin (n + 1)`:
    the smallest neighbor `u` of `v` with `H.dist 0 u + 1 = H.dist 0 v`. -/
noncomputable def penroseParent (H : SimpleGraph (Fin (n + 1))) (hH : H.Connected)
    (v : Fin (n + 1)) (hv : v ≠ 0) : Fin (n + 1) :=
  letI : DecidablePred (fun u => H.Adj u v ∧ H.dist 0 u + 1 = H.dist 0 v) := Classical.decPred _
  let S := Finset.univ.filter (fun u => H.Adj u v ∧ H.dist 0 u + 1 = H.dist 0 v)
  have hne : S.Nonempty := by
    obtain ⟨u, hu⟩ := exists_pred_neighbor hH hv
    exact ⟨u, Finset.mem_filter.mpr ⟨Finset.mem_univ u, hu⟩⟩
  S.min' hne

private lemma penroseParent_spec (H : SimpleGraph (Fin (n + 1))) (hH : H.Connected)
    (v : Fin (n + 1)) (hv : v ≠ 0) :
    H.Adj (penroseParent H hH v hv) v ∧
      H.dist 0 (penroseParent H hH v hv) + 1 = H.dist 0 v := by
  unfold penroseParent
  letI : DecidablePred (fun u => H.Adj u v ∧ H.dist 0 u + 1 = H.dist 0 v) := Classical.decPred _
  have hne : (Finset.univ.filter (fun u => H.Adj u v ∧ H.dist 0 u + 1 = H.dist 0 v)).Nonempty := by
    obtain ⟨u, hu⟩ := exists_pred_neighbor hH hv
    exact ⟨u, Finset.mem_filter.mpr ⟨Finset.mem_univ u, hu⟩⟩
  exact (Finset.mem_filter.mp (Finset.min'_mem _ hne)).2

private lemma penroseParent_le (H : SimpleGraph (Fin (n + 1))) (hH : H.Connected)
    {v u : Fin (n + 1)} (hv : v ≠ 0) (hadj : H.Adj u v)
    (hdist : H.dist 0 u + 1 = H.dist 0 v) :
    penroseParent H hH v hv ≤ u := by
  unfold penroseParent
  letI : DecidablePred (fun w => H.Adj w v ∧ H.dist 0 w + 1 = H.dist 0 v) := Classical.decPred _
  exact Finset.min'_le _ u (Finset.mem_filter.mpr ⟨Finset.mem_univ u, hadj, hdist⟩)

/-- The Penrose spanning tree `penroseTree H hH` associated to a connected graph `H`
    on `Fin (n + 1)` with root `0`. -/
noncomputable def penroseTree (H : SimpleGraph (Fin (n + 1))) (hH : H.Connected) :
    SimpleGraph (Fin (n + 1)) where
  Adj u v :=
    (∃ hv : v ≠ 0, u = penroseParent H hH v hv) ∨
    (∃ hu : u ≠ 0, v = penroseParent H hH u hu)
  symm := ⟨fun _ _ h => h.symm⟩
  loopless := ⟨fun v h => by
    rcases h with ⟨hv, heq⟩ | ⟨hv, heq⟩
    · have := (penroseParent_spec H hH v hv).2; rw [← heq] at this; omega
    · have := (penroseParent_spec H hH v hv).2; rw [← heq] at this; omega⟩

private lemma penroseTree_le (H : SimpleGraph (Fin (n + 1))) (hH : H.Connected) :
    penroseTree H hH ≤ H := by
  intro u v h
  rcases h with ⟨hv, rfl⟩ | ⟨hu, rfl⟩
  · exact (penroseParent_spec H hH v hv).1
  · exact (penroseParent_spec H hH u hu).1.symm

private lemma penroseTree_connected (H : SimpleGraph (Fin (n + 1))) (hH : H.Connected) :
    (penroseTree H hH).Connected := by
  refine SimpleGraph.Connected.mk ?_
  have hreach0 : ∀ k : ℕ, ∀ v : Fin (n + 1), H.dist 0 v = k →
      (penroseTree H hH).Reachable 0 v := by
    intro k
    induction k with
    | zero =>
      intro v hv
      have : v = 0 := by
        by_contra hne
        have := (penroseParent_spec H hH v hne).2
        omega
      subst this
      exact SimpleGraph.Reachable.refl 0
    | succ k ih =>
      intro v hv
      have hne : v ≠ 0 := by
        intro h0; subst h0; simp at hv
      let p := penroseParent H hH v hne
      have hp_dist : H.dist 0 p = k := by
        have hspec := (penroseParent_spec H hH v hne).2
        change H.dist 0 (penroseParent H hH v hne) = k
        omega
      have hreach_p : (penroseTree H hH).Reachable 0 p := ih p hp_dist
      have hadj : (penroseTree H hH).Adj p v := Or.inl ⟨hne, rfl⟩
      exact hreach_p.trans hadj.reachable
  intro u v
  exact (hreach0 (H.dist 0 u) u rfl).symm.trans (hreach0 (H.dist 0 v) v rfl)

private lemma penroseTree_edge_count (H : SimpleGraph (Fin (n + 1))) (hH : H.Connected) :
    letI : Fintype (penroseTree H hH).edgeSet := Fintype.ofFinite _
    (penroseTree H hH).edgeFinset.card ≤ n := by
  letI : Fintype (penroseTree H hH).edgeSet := Fintype.ofFinite _
  let φ : {v : Fin (n + 1) // v ≠ 0} → Sym2 (Fin (n + 1)) :=
    fun v => s(penroseParent H hH v.1 v.2, v.1)
  have hsub : (penroseTree H hH).edgeFinset ⊆
      (Finset.univ.filter (fun v : Fin (n + 1) => v ≠ 0)).image
        (fun v => if hv : v ≠ 0 then s(penroseParent H hH v hv, v) else s(0, 0)) := by
    intro e he
    induction e using Sym2.ind with
    | _ u v =>
      have hadj : (penroseTree H hH).Adj u v := (SimpleGraph.mem_edgeFinset).mp he
      rcases hadj with ⟨hv, rfl⟩ | ⟨hu, rfl⟩
      · refine Finset.mem_image.mpr ⟨v, Finset.mem_filter.mpr ⟨Finset.mem_univ v, hv⟩, ?_⟩
        simp [hv]
      · refine Finset.mem_image.mpr ⟨u, Finset.mem_filter.mpr ⟨Finset.mem_univ u, hu⟩, ?_⟩
        simp [hu, Sym2.eq_swap]
  have hcard1 := Finset.card_le_card hsub
  have hcard2 := Finset.card_image_le
    (s := Finset.univ.filter (fun v : Fin (n + 1) => v ≠ 0))
    (f := fun v => if hv : v ≠ 0 then s(penroseParent H hH v hv, v) else s(0, 0))
  have hcard3 : (Finset.univ.filter (fun v : Fin (n + 1) => v ≠ 0)).card = n := by
    have : Finset.univ.filter (fun v : Fin (n + 1) => v ≠ 0) = Finset.univ.erase 0 := by
      ext v; simp
    rw [this, Finset.card_erase_of_mem (Finset.mem_univ 0), Finset.card_fin]
    omega
  omega

private lemma penroseTree_isTree (H : SimpleGraph (Fin (n + 1))) (hH : H.Connected) :
    (penroseTree H hH).IsTree := by
  letI : Fintype (penroseTree H hH).edgeSet := Fintype.ofFinite _
  rw [SimpleGraph.isTree_iff_connected_and_card]
  refine ⟨penroseTree_connected H hH, ?_⟩
  have hle := penroseTree_edge_count H hH
  have hge := (penroseTree_connected H hH).card_vert_le_card_edgeSet_add_one
  have hcardV : Fintype.card (Fin (n + 1)) = n + 1 := Fintype.card_fin (n + 1)
  have hcardE : (penroseTree H hH).edgeFinset.card = Nat.card (penroseTree H hH).edgeSet := by
    rw [Nat.card_eq_fintype_card, SimpleGraph.edgeFinset_card]
  have hcardV' : Nat.card (Fin (n + 1)) = n + 1 := by
    rw [Nat.card_eq_fintype_card, hcardV]
  omega

/-- Two graphs `H, T` with `T ≤ H` and `T` a tree, where every edge of `H \ T` is
    either horizontal (`d_T(u) = d_T(v)`) or goes from a larger vertex than `parent_T`. -/
noncomputable def penroseMax (G T : SimpleGraph (Fin (n + 1))) (hT : T.IsTree) :
    SimpleGraph (Fin (n + 1)) where
  Adj u v :=
    T.Adj u v ∨
    (G.Adj u v ∧
      (T.dist 0 u = T.dist 0 v ∨
        (T.dist 0 u + 1 = T.dist 0 v ∧ ∃ hv : v ≠ 0, penroseParent T hT.connected v hv < u) ∨
        (T.dist 0 v + 1 = T.dist 0 u ∧ ∃ hu : u ≠ 0, penroseParent T hT.connected u hu < v)))
  symm := ⟨fun _ _ h => by
    rcases h with h | ⟨hg, h1 | h2 | h3⟩
    · exact Or.inl h.symm
    · exact Or.inr ⟨hg.symm, Or.inl h1.symm⟩
    · exact Or.inr ⟨hg.symm, Or.inr (Or.inr h2)⟩
    · exact Or.inr ⟨hg.symm, Or.inr (Or.inl h3)⟩⟩
  loopless := ⟨fun v h => by
    rcases h with h | ⟨hg, _⟩
    · exact T.loopless.irrefl v h
    · exact G.loopless.irrefl v hg⟩

private lemma dist_le_of_le {H G : SimpleGraph (Fin (n + 1))} (hHG : H ≤ G)
    (hH : H.Connected) (u v : Fin (n + 1)) :
    G.dist u v ≤ H.dist u v := by
  obtain ⟨w, hw⟩ := (hH.preconnected u v).exists_walk_length_eq_dist
  have hlen : (w.map (SimpleGraph.Hom.ofLE hHG)).length = w.length := by simp
  exact (G.dist_le (w.map (SimpleGraph.Hom.ofLE hHG))).trans (by rw [hlen, hw])

private lemma penroseParent_eq_of_tree {T : SimpleGraph (Fin (n + 1))} (hT : T.IsTree)
    {u v : Fin (n + 1)} (hv : v ≠ 0) (hadj : T.Adj u v)
    (hdist : T.dist 0 u + 1 = T.dist 0 v) :
    penroseParent T hT.connected v hv = u := by
  let p := penroseParent T hT.connected v hv
  by_contra hne
  have hp := penroseParent_spec T hT.connected v hv
  obtain ⟨wp, hwp⟩ := (hT.connected.preconnected 0 p).exists_walk_length_eq_dist
  obtain ⟨wu, hwu⟩ := (hT.connected.preconnected 0 u).exists_walk_length_eq_dist
  have hpath_of_dist : ∀ {a b : Fin (n + 1)} (w : T.Walk a b),
      w.length = T.dist a b → w.IsPath := by
    intro a b w hw
    induction w with
    | nil => exact SimpleGraph.Walk.IsPath.nil
    | cons hadj q ih =>
      rename_i x y z
      have htri : T.dist x z ≤ T.dist x y + T.dist y z := hT.connected.dist_triangle
      have h1 : T.dist x y = 1 := SimpleGraph.dist_eq_one_iff_adj.mpr hadj
      have hq_le : T.dist y z ≤ q.length := T.dist_le q
      have hq_dist : q.length = T.dist y z := by
        simp only [SimpleGraph.Walk.length_cons] at hw
        omega
      refine SimpleGraph.Walk.IsPath.cons (ih hq_dist) ?_
      intro hx
      have hspec : (q.takeUntil x hx).length + (q.dropUntil x hx).length = q.length := by
        rw [← SimpleGraph.Walk.length_append, q.take_spec hx]
      have hdrop_le : (q.dropUntil x hx).length ≤ q.length := by omega
      have hd_xz : T.dist x z ≤ (q.dropUntil x hx).length := T.dist_le (q.dropUntil x hx)
      simp only [SimpleGraph.Walk.length_cons] at hw
      omega
  have hp_path : (wp.append (SimpleGraph.Walk.cons hp.1 .nil)).IsPath := by
    refine SimpleGraph.Walk.IsPath.mk' ?_
    rw [SimpleGraph.Walk.support_append]
    refine List.nodup_append.mpr ⟨(hpath_of_dist wp hwp).support_nodup, by simp, ?_⟩
    intro w hw z hz heq
    have hzeq : z = v := by
      simpa [SimpleGraph.Walk.support_cons, SimpleGraph.Walk.support_nil] using hz
    rw [heq, hzeq] at hw
    have hle := (T.dist_le (wp.takeUntil v hw)).trans (wp.length_takeUntil_le_length hw)
    have hp2 : T.dist 0 p + 1 = T.dist 0 v := hp.2
    omega
  have hu_path : (wu.append (SimpleGraph.Walk.cons hadj .nil)).IsPath := by
    refine SimpleGraph.Walk.IsPath.mk' ?_
    rw [SimpleGraph.Walk.support_append]
    refine List.nodup_append.mpr ⟨(hpath_of_dist wu hwu).support_nodup, by simp, ?_⟩
    intro w hw z hz heq
    have hzeq : z = v := by
      simpa [SimpleGraph.Walk.support_cons, SimpleGraph.Walk.support_nil] using hz
    rw [heq, hzeq] at hw
    have hle := (T.dist_le (wu.takeUntil v hw)).trans (wu.length_takeUntil_le_length hw)
    omega
  have heq : wp.append (SimpleGraph.Walk.cons hp.1 .nil) =
      wu.append (SimpleGraph.Walk.cons hadj .nil) :=
    (hT.existsUnique_path 0 v).unique hp_path hu_path
  have hgv := congrArg (fun q : T.Walk 0 v => q.getVert (T.dist 0 v - 1)) heq
  have h1 : (wp.append (SimpleGraph.Walk.cons hp.1 .nil)).getVert (T.dist 0 v - 1) = p := by
    have hidx : T.dist 0 v - 1 = wp.length := by
      have := hp.2; change T.dist 0 p + 1 = T.dist 0 v at this; omega
    rw [hidx]
    simp [SimpleGraph.Walk.getVert_append]
  have h2 : (wu.append (SimpleGraph.Walk.cons hadj .nil)).getVert (T.dist 0 v - 1) = u := by
    have hidx : T.dist 0 v - 1 = wu.length := by omega
    rw [hidx]
    simp [SimpleGraph.Walk.getVert_append]
  rw [h1, h2] at hgv
  exact hne hgv

private lemma tree_dist_ne_of_adj {T : SimpleGraph (Fin (n + 1))} (hT : T.IsTree)
    {u v : Fin (n + 1)} (huv : T.Adj u v) :
    T.dist 0 u ≠ T.dist 0 v := by
  let col := hT.coloringTwoOfVert 0
  have hpar : ∀ {a b : Fin (n + 1)} (w : T.Walk a b),
      (col b).val % 2 = ((col a).val + w.length) % 2 := by
    intro a b w
    induction w with
    | nil => simp
    | cons hadj q ih =>
      rename_i x y z
      have hne : col x ≠ col y := col.valid hadj
      have h1 := (col x).isLt
      have h2 := (col y).isLt
      have h3 : (col x).val ≠ (col y).val := fun h => hne (Fin.ext h)
      simp only [SimpleGraph.Walk.length_cons]
      omega
  intro heq
  obtain ⟨wu, hwu⟩ := (hT.connected.preconnected 0 u).exists_walk_length_eq_dist
  obtain ⟨wv, hwv⟩ := (hT.connected.preconnected 0 v).exists_walk_length_eq_dist
  have hcu := hpar wu
  have hcv := hpar wv
  have hcol_eq : col u = col v := by
    apply Fin.ext
    have h1 := (col u).isLt
    have h2 := (col v).isLt
    omega
  exact col.valid huv hcol_eq

/-- For a connected `H ≤ G`, `dist 0 v` in `H` equals `dist 0 v` in `penroseTree H hH`. -/
private lemma penroseTree_dist_eq (H : SimpleGraph (Fin (n + 1))) (hH : H.Connected)
    (v : Fin (n + 1)) :
    (penroseTree H hH).dist 0 v = H.dist 0 v := by
  apply le_antisymm
  · -- By induction on `H.dist 0 v`, `T.dist 0 v ≤ H.dist 0 v`.
    have haux : ∀ k : ℕ, ∀ v : Fin (n + 1), H.dist 0 v = k →
        (penroseTree H hH).dist 0 v ≤ k := by
      intro k
      induction k with
      | zero =>
        intro v hv
        have : v = 0 := by
          by_contra hne
          have := (penroseParent_spec H hH v hne).2; omega
        subst this; simp
      | succ k ih =>
        intro v hv
        have hne : v ≠ 0 := by intro h0; subst h0; simp at hv
        let p := penroseParent H hH v hne
        have hp_dist : H.dist 0 p = k := by
          have hspec := (penroseParent_spec H hH v hne).2
          change H.dist 0 (penroseParent H hH v hne) = k
          omega
        have htp : (penroseTree H hH).dist 0 p ≤ k := ih p hp_dist
        have hadj : (penroseTree H hH).Adj p v := Or.inl ⟨hne, rfl⟩
        calc (penroseTree H hH).dist 0 v
            ≤ (penroseTree H hH).dist 0 p + (penroseTree H hH).dist p v :=
              (penroseTree_connected H hH).dist_triangle
          _ = (penroseTree H hH).dist 0 p + 1 := by
              rw [SimpleGraph.dist_eq_one_iff_adj.mpr hadj]
          _ ≤ k + 1 := Nat.add_le_add_right htp 1
    exact haux (H.dist 0 v) v rfl
  · exact dist_le_of_le (penroseTree_le H hH) (penroseTree_connected H hH) 0 v

/-- **Characterization of Penrose fibers:**
    for any connected `H ≤ G` and any spanning tree `T` of `G`,
    `penroseTree H hH = T ↔ T ≤ H ∧ H ≤ penroseMax G T hT`. -/
private lemma penroseTree_eq_iff (G : SimpleGraph (Fin (n + 1)))
    (H : SimpleGraph (Fin (n + 1))) (hHG : H ≤ G) (hH : H.Connected)
    (T : SimpleGraph (Fin (n + 1))) (hT : T.IsTree) :
    penroseTree H hH = T ↔ T ≤ H ∧ H ≤ penroseMax G T hT := by
  constructor
  · rintro rfl
    refine ⟨penroseTree_le H hH, ?_⟩
    intro u v huv
    by_cases ht : (penroseTree H hH).Adj u v
    · exact Or.inl ht
    · right
      refine ⟨hHG huv, ?_⟩
      have hd_u : (penroseTree H hH).dist 0 u = H.dist 0 u := penroseTree_dist_eq H hH u
      have hd_v : (penroseTree H hH).dist 0 v = H.dist 0 v := penroseTree_dist_eq H hH v
      have htri1 : H.dist 0 v ≤ H.dist 0 u + 1 := by
        calc H.dist 0 v ≤ H.dist 0 u + H.dist u v := hH.dist_triangle
          _ = H.dist 0 u + 1 := by rw [SimpleGraph.dist_eq_one_iff_adj.mpr huv]
      have htri2 : H.dist 0 u ≤ H.dist 0 v + 1 := by
        calc H.dist 0 u ≤ H.dist 0 v + H.dist v u := hH.dist_triangle
          _ = H.dist 0 v + 1 := by rw [SimpleGraph.dist_eq_one_iff_adj.mpr huv.symm]
      by_cases h1 : H.dist 0 u = H.dist 0 v
      · exact Or.inl (by omega)
      · by_cases h2 : H.dist 0 u + 1 = H.dist 0 v
        · right; left
          have hv : v ≠ 0 := by intro h0; subst h0; simp at h2
          refine ⟨by omega, hv, ?_⟩
          have hpar_eq : penroseParent (penroseTree H hH) (penroseTree_isTree H hH).connected v hv =
              penroseParent H hH v hv := by
            apply penroseParent_eq_of_tree (penroseTree_isTree H hH) hv
            · exact Or.inl ⟨hv, rfl⟩
            · rw [penroseTree_dist_eq H hH, penroseTree_dist_eq H hH]
              exact (penroseParent_spec H hH v hv).2
          rw [hpar_eq]
          have hle := penroseParent_le H hH hv huv h2
          have hne : penroseParent H hH v hv ≠ u := by
            intro heq
            exact ht (Or.inl ⟨hv, heq.symm⟩)
          exact lt_of_le_of_ne hle hne
        · right; right
          have h3 : H.dist 0 v + 1 = H.dist 0 u := by omega
          have hu : u ≠ 0 := by intro h0; subst h0; simp at h3
          refine ⟨by omega, hu, ?_⟩
          have hpar_eq : penroseParent (penroseTree H hH) (penroseTree_isTree H hH).connected u hu =
              penroseParent H hH u hu := by
            apply penroseParent_eq_of_tree (penroseTree_isTree H hH) hu
            · exact Or.inl ⟨hu, rfl⟩
            · rw [penroseTree_dist_eq H hH, penroseTree_dist_eq H hH]
              exact (penroseParent_spec H hH u hu).2
          rw [hpar_eq]
          have hle := penroseParent_le H hH hu huv.symm h3
          have hne : penroseParent H hH u hu ≠ v := by
            intro heq
            exact ht (Or.inr ⟨hu, heq.symm⟩)
          exact lt_of_le_of_ne hle hne
  · rintro ⟨hTH, hHM⟩
    -- First show `H.dist 0 v = T.dist 0 v` for all `v`.
    have hdist_eq : ∀ v : Fin (n + 1), H.dist 0 v = T.dist 0 v := by
      intro v
      apply le_antisymm
      · exact dist_le_of_le hTH hT.connected 0 v
      · -- Every edge in `penroseMax G T hT` changes `T.dist 0 ·` by at most `1`.
        have hwalk : ∀ w : H.Walk 0 v, T.dist 0 v ≤ w.length := by
          intro w
          have hgen : ∀ {a b : Fin (n + 1)} (p : H.Walk a b),
              T.dist 0 b ≤ T.dist 0 a + p.length := by
            intro a b p
            induction p with
            | nil => simp
            | cons hadj q ih =>
              rename_i x y z
              have hxy : T.dist 0 y ≤ T.dist 0 x + 1 := by
                rcases hHM hadj with ht | ⟨_, h1 | ⟨h2, _⟩ | ⟨h3, _⟩⟩
                · calc T.dist 0 y ≤ T.dist 0 x + T.dist x y := hT.connected.dist_triangle
                    _ = T.dist 0 x + 1 := by rw [SimpleGraph.dist_eq_one_iff_adj.mpr ht]
                · omega
                · omega
                · omega
              calc T.dist 0 z ≤ T.dist 0 y + q.length := ih
                _ ≤ T.dist 0 x + 1 + q.length := Nat.add_le_add_right hxy _
                _ = T.dist 0 x + (SimpleGraph.Walk.cons hadj q).length := by simp; omega
          have := hgen w
          simpa using this
        obtain ⟨w, hw⟩ := (hH.preconnected 0 v).exists_walk_length_eq_dist
        exact (hwalk w).trans hw.le
    -- Now show `penroseParent H hH v hv = penroseParent T hT.connected v hv` for all `v ≠ 0`.
    have hpar_eq : ∀ (v : Fin (n + 1)) (hv : v ≠ 0),
        penroseParent H hH v hv = penroseParent T hT.connected v hv := by
      intro v hv
      apply le_antisymm
      · have hpT := penroseParent_spec T hT.connected v hv
        apply penroseParent_le H hH hv (hTH hpT.1)
        rw [hdist_eq, hdist_eq]
        exact hpT.2
      · have hpH := penroseParent_spec H hH v hv
        have hpT_dist : T.dist 0 (penroseParent H hH v hv) + 1 = T.dist 0 v := by
          rw [← hdist_eq, ← hdist_eq]
          exact hpH.2
        rcases hHM hpH.1 with ht | ⟨_, h1 | ⟨h2, _, hlt⟩ | ⟨h3, _⟩⟩
        · exact (penroseParent_eq_of_tree hT hv ht hpT_dist).le
        · omega
        · exact hlt.le
        · omega
    ext u v
    constructor
    · rintro (⟨hv, rfl⟩ | ⟨hu, rfl⟩)
      · rw [hpar_eq v hv]
        exact (penroseParent_spec T hT.connected v hv).1
      · rw [hpar_eq u hu]
        exact (penroseParent_spec T hT.connected u hu).1.symm
    · intro huv
      have htri1 : T.dist 0 v ≤ T.dist 0 u + 1 := by
        calc T.dist 0 v ≤ T.dist 0 u + T.dist u v := hT.connected.dist_triangle
          _ = T.dist 0 u + 1 := by rw [SimpleGraph.dist_eq_one_iff_adj.mpr huv]
      have htri2 : T.dist 0 u ≤ T.dist 0 v + 1 := by
        calc T.dist 0 u ≤ T.dist 0 v + T.dist v u := hT.connected.dist_triangle
          _ = T.dist 0 v + 1 := by rw [SimpleGraph.dist_eq_one_iff_adj.mpr huv.symm]
      have hne_d : T.dist 0 u ≠ T.dist 0 v := tree_dist_ne_of_adj hT huv
      by_cases h1 : T.dist 0 u + 1 = T.dist 0 v
      · have hv : v ≠ 0 := by intro h0; subst h0; simp at h1
        left
        refine ⟨hv, ?_⟩
        rw [hpar_eq v hv]
        exact (penroseParent_eq_of_tree hT hv huv h1).symm
      · have h2 : T.dist 0 v + 1 = T.dist 0 u := by omega
        have hu : u ≠ 0 := by intro h0; subst h0; simp at h2
        right
        refine ⟨hu, ?_⟩
        rw [hpar_eq u hu]
        exact (penroseParent_eq_of_tree hT hu huv.symm h2).symm

/-- **The alternating sum over a Boolean interval `[T, M]` is bounded by `1` in absolute value.** -/
private lemma abs_sum_interval_neg_one_pow_le_one (G T M : SimpleGraph (Fin (n + 1)))
    (hTM : T ≤ M) (_hMG : M ≤ G) :
    letI : DecidablePred (fun H : SimpleGraph (Fin (n + 1)) => T ≤ H ∧ H ≤ M) :=
      Classical.decPred _
    letI : Fintype (SimpleGraph (Fin (n + 1))) := Fintype.ofFinite _
    |∑ H ∈ Finset.univ.filter (fun H => T ≤ H ∧ H ≤ M),
      letI : Fintype H.edgeSet := Fintype.ofFinite _
      (-1 : ℝ) ^ H.edgeFinset.card| ≤ 1 := by
  classical
  letI : Fintype T.edgeSet := Fintype.ofFinite _
  letI : Fintype M.edgeSet := Fintype.ofFinite _
  let E := M.edgeFinset \ T.edgeFinset
  have hbij :
      ∑ H ∈ Finset.univ.filter (fun H : SimpleGraph (Fin (n + 1)) => T ≤ H ∧ H ≤ M),
        (-1 : ℝ) ^ H.edgeFinset.card =
      ∑ F ∈ E.powerset, (-1 : ℝ) ^ (T.edgeFinset.card + F.card) := by
    refine Finset.sum_nbij
      (fun H => H.edgeFinset \ T.edgeFinset)
      ?_ ?_ ?_ ?_
    · intro H hH
      have hHM : H ≤ M := (Finset.mem_filter.mp hH).2.2
      rw [Finset.mem_powerset]
      intro e he
      rw [Finset.mem_sdiff] at he ⊢
      exact ⟨SimpleGraph.edgeFinset_mono hHM he.1, he.2⟩
    · intro H₁ hH₁ H₂ hH₂ heq
      have hT1 : T ≤ H₁ := (Finset.mem_filter.mp hH₁).2.1
      have hT2 : T ≤ H₂ := (Finset.mem_filter.mp hH₂).2.1
      have hsub1 : T.edgeFinset ⊆ H₁.edgeFinset := SimpleGraph.edgeFinset_mono hT1
      have hsub2 : T.edgeFinset ⊆ H₂.edgeFinset := SimpleGraph.edgeFinset_mono hT2
      have hEeq : H₁.edgeFinset = H₂.edgeFinset := by
        dsimp only at heq
        rw [← Finset.union_sdiff_of_subset hsub1, ← Finset.union_sdiff_of_subset hsub2, heq]
      exact SimpleGraph.edgeFinset_inj.mp hEeq
    · intro F hF
      rw [Finset.mem_coe, Finset.mem_powerset] at hF
      let H : SimpleGraph (Fin (n + 1)) := SimpleGraph.fromEdgeSet (T.edgeSet ∪ (F : Set _))
      refine ⟨H, ?_, ?_⟩
      · refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_, ?_⟩
        · intro u v huv
          have hmem : s(u, v) ∈ T.edgeSet ∪ (F : Set _) := Or.inl huv
          exact ⟨hmem, T.ne_of_adj huv⟩
        · intro u v huv
          have hmem : s(u, v) ∈ T.edgeSet ∪ (F : Set _) := huv.1
          rcases hmem with ht | hf
          · exact hTM ht
          · have : s(u, v) ∈ E := hF hf
            exact (SimpleGraph.mem_edgeFinset.mp (Finset.mem_sdiff.mp this).1)
      · ext e
        simp only [H, Finset.mem_sdiff, SimpleGraph.mem_edgeFinset,
          SimpleGraph.edgeSet_fromEdgeSet, Set.mem_sdiff, Set.mem_union,
          Finset.mem_coe]
        have hnotdiag : ∀ x ∈ F, ¬ x.IsDiag := by
          intro x hx
          have hmemM : x ∈ M.edgeFinset := (Finset.mem_sdiff.mp (hF hx)).1
          exact M.not_isDiag_of_mem_edgeSet (SimpleGraph.mem_edgeFinset.mp hmemM)
        constructor
        · rintro ⟨⟨ht | hf, _⟩, hneT⟩
          · exact absurd ht hneT
          · exact hf
        · intro hf
          refine ⟨⟨Or.inr hf, hnotdiag e hf⟩, ?_⟩
          exact fun ht => (Finset.mem_sdiff.mp (hF hf)).2 (SimpleGraph.mem_edgeFinset.mpr ht)
    · intro H hH
      have hTH : T ≤ H := (Finset.mem_filter.mp hH).2.1
      have hsub : T.edgeFinset ⊆ H.edgeFinset := SimpleGraph.edgeFinset_mono hTH
      congr 1
      have := Finset.card_sdiff_add_card_eq_card hsub
      omega
  have hbij' :
      |∑ H ∈ (@Finset.univ (SimpleGraph (Fin (n + 1))) (Fintype.ofFinite _)).filter
          (fun H => T ≤ H ∧ H ≤ M),
        (letI : Fintype H.edgeSet := Fintype.ofFinite _; (-1 : ℝ) ^ H.edgeFinset.card)| =
      |∑ F ∈ E.powerset, (-1 : ℝ) ^ (T.edgeFinset.card + F.card)| := by
    congr 1
    refine Eq.trans ?_ hbij
    refine Finset.sum_congr (by ext H; simp) fun H _ => ?_
    congr 1; congr 1; exact congrArg (fun inst => @SimpleGraph.edgeFinset _ H inst) (Subsingleton.elim _ _)
  have hbound_E : |∑ F ∈ E.powerset, (-1 : ℝ) ^ (T.edgeFinset.card + F.card)| ≤ 1 := by
    have hfactor : ∑ F ∈ E.powerset, (-1 : ℝ) ^ (T.edgeFinset.card + F.card) =
        (-1 : ℝ) ^ T.edgeFinset.card * ∑ F ∈ E.powerset, (-1 : ℝ) ^ F.card := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun F _ => ?_
      rw [pow_add]
    rw [hfactor, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul]
    by_cases hE : E = ∅
    · simp [hE]
    · have hsum_zero : ∑ F ∈ E.powerset, (-1 : ℝ) ^ F.card = 0 := by
        have hcard : ∑ m ∈ E.powerset, (-1 : ℤ) ^ m.card = 0 := by
          simpa [hE] using Finset.sum_powerset_neg_one_pow_card (x := E)
        exact_mod_cast hcard
      rw [hsum_zero, abs_zero]
      norm_num
  refine (le_of_eq ?_).trans hbound_E
  refine Eq.trans ?_ hbij'
  congr 1
  exact Finset.sum_congr (by ext H; simp) fun H _ => rfl

/-- **Penrose Tree-Graph Inequality (1967):**
    For any simple graph `G` on `Fin (n + 1)`,
    `|∑_{H ≤ G connected} (-1)^{|E(H)|}| ≤ #{spanning trees of G}`. -/
theorem penrose_ineq (G : SimpleGraph (Fin (n + 1))) :
    |ursellGraph G| ≤ ((spanningTrees G).card : ℝ) := by
  classical
  unfold ursellGraph
  have hpart :
      ∑ H ∈ connSubgraphs G, (-1 : ℝ) ^ H.edgeFinset.card =
      ∑ T ∈ spanningTrees G,
        ∑ H ∈ (connSubgraphs G).filter (fun H =>
          ∃ hH : H.Connected, penroseTree H hH = T),
          (-1 : ℝ) ^ H.edgeFinset.card := by
    refine (Finset.sum_fiberwise_of_maps_to (t := spanningTrees G)
      (g := fun H : SimpleGraph (Fin (n + 1)) =>
        if hH : H.Connected then penroseTree H hH else ⊥) ?_ _).symm.trans ?_
    · intro H hH
      have hHmem : H ≤ G ∧ H.Connected := by simpa [connSubgraphs] using hH
      have hHc : H.Connected := hHmem.2
      simp only [hHc, dite_true]
      simp only [spanningTrees, Finset.mem_filter, Finset.mem_univ, true_and]
      exact ⟨(penroseTree_le H hHc).trans hHmem.1, penroseTree_isTree H hHc⟩
    · refine Finset.sum_congr rfl fun T _ => ?_
      refine Finset.sum_congr ?_ fun _ _ => rfl
      ext H
      simp only [Finset.mem_filter]
      constructor
      · rintro ⟨hH, hT⟩
        have hHc : H.Connected := (by simpa [connSubgraphs] using hH : H ≤ G ∧ H.Connected).2
        exact ⟨hH, hHc, by simpa [hHc] using hT⟩
      · rintro ⟨hH, hHc, hT⟩
        exact ⟨hH, by simpa [hHc] using hT⟩
  have hpart' :
      ∑ H ∈ connSubgraphs G,
        (letI : Fintype H.edgeSet := Fintype.ofFinite _; (-1 : ℝ) ^ H.edgeFinset.card) =
      ∑ T ∈ spanningTrees G,
        ∑ H ∈ (connSubgraphs G).filter (fun H =>
          ∃ hH : H.Connected, penroseTree H hH = T),
          (-1 : ℝ) ^ H.edgeFinset.card := by
    refine Eq.trans ?_ hpart
    refine Finset.sum_congr rfl fun H _ => ?_
    congr 2
    exact congrArg (fun inst => @SimpleGraph.edgeFinset _ H inst) (Subsingleton.elim _ _)
  rw [hpart']
  calc |∑ T ∈ spanningTrees G,
          ∑ H ∈ (connSubgraphs G).filter (fun H =>
            ∃ hH : H.Connected, penroseTree H hH = T),
            (-1 : ℝ) ^ H.edgeFinset.card|
      ≤ ∑ T ∈ spanningTrees G,
          |∑ H ∈ (connSubgraphs G).filter (fun H =>
            ∃ hH : H.Connected, penroseTree H hH = T),
            (-1 : ℝ) ^ H.edgeFinset.card| :=
        Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ T ∈ spanningTrees G, (1 : ℝ) := by
        refine Finset.sum_le_sum fun T hT => ?_
        have hTmem : T ≤ G ∧ T.IsTree := by
          simpa [spanningTrees] using hT
        have hTG : T ≤ G := hTmem.1
        have hTt : T.IsTree := hTmem.2
        have hfib : (connSubgraphs G).filter (fun H =>
            ∃ hH : H.Connected, penroseTree H hH = T) =
            Finset.univ.filter (fun H => T ≤ H ∧ H ≤ penroseMax G T hTt) := by
          ext H
          simp only [Finset.mem_filter, Finset.mem_univ, true_and, connSubgraphs]
          constructor
          · rintro ⟨⟨hHG, hHc⟩, _, rfl⟩
            exact (penroseTree_eq_iff G H hHG hHc _ _).mp rfl
          · rintro ⟨hTH, hHM⟩
            have hHc : H.Connected := hTt.connected.mono hTH
            have hHG : H ≤ G := fun u v huv => by
              rcases hHM huv with ht | ⟨hg, _⟩
              · exact hTG ht
              · exact hg
            exact ⟨⟨hHG, hHc⟩, hHc, (penroseTree_eq_iff G H hHG hHc T hTt).mpr ⟨hTH, hHM⟩⟩
        rw [hfib]
        have hbound := abs_sum_interval_neg_one_pow_le_one G T (penroseMax G T hTt)
          (fun _ _ h => Or.inl h)
          (fun _ _ h => by rcases h with ht | ⟨hg, _⟩; exact hTG ht; exact hg)
        refine (le_of_eq ?_).trans hbound
        congr 1
        refine Finset.sum_congr (by ext H; simp) fun H _ => ?_
        congr 2
        exact congrArg (fun inst => @SimpleGraph.edgeFinset _ H inst) (Subsingleton.elim _ _)
    _ = ((spanningTrees G).card : ℝ) := by simp

end Penrose

/-! ### 3. Cluster expansion terms, tree sums, and Kotecký–Preiss bounds -/

section KPMain

variable {γ : Type*} [Fintype γ]

/-- The `n`-th order pinned Ursell cluster term at polymer `x` with decay weight `d`. -/
noncomputable def clusterTerm (P : PolymerSystem γ) (d : γ → ℝ) (n : ℕ) (x : γ) : ℝ :=
  ((n.factorial : ℝ)⁻¹) * ∑ f : Fin n → γ,
    |ursellGraph (incompatGraph P x f)| *
      ∏ i : Fin n, (|P.w (f i)| * Real.exp (d (f i)))

/-- The `n`-th order pinned spanning-tree term at polymer `x` with decay weight `d`. -/
noncomputable def treeTerm (P : PolymerSystem γ) (d : γ → ℝ) (n : ℕ) (x : γ) : ℝ :=
  ((n.factorial : ℝ)⁻¹) * ∑ f : Fin n → γ,
    ((spanningTrees (incompatGraph P x f)).card : ℝ) *
      ∏ i : Fin n, (|P.w (f i)| * Real.exp (d (f i)))

/-- The truncated pinned tree sum up to order `N` (inclusive). -/
noncomputable def treeSum (P : PolymerSystem γ) (d : γ → ℝ) (N : ℕ) (x : γ) : ℝ :=
  ∑ n ∈ Finset.range (N + 1), treeTerm P d n x

/-- `0 ≤ clusterTerm P d n x`. -/
theorem clusterTerm_nonneg (P : PolymerSystem γ) (d : γ → ℝ) (n : ℕ) (x : γ) :
    0 ≤ clusterTerm P d n x := by
  unfold clusterTerm
  refine mul_nonneg (inv_nonneg.mpr (Nat.cast_nonneg _)) ?_
  refine Finset.sum_nonneg fun f _ => ?_
  exact mul_nonneg (abs_nonneg _)
    (Finset.prod_nonneg fun i _ => mul_nonneg (abs_nonneg _) (Real.exp_pos _).le)

/-- `0 ≤ treeTerm P d n x`. -/
theorem treeTerm_nonneg (P : PolymerSystem γ) (d : γ → ℝ) (n : ℕ) (x : γ) :
    0 ≤ treeTerm P d n x := by
  unfold treeTerm
  refine mul_nonneg (inv_nonneg.mpr (Nat.cast_nonneg _)) ?_
  refine Finset.sum_nonneg fun f _ => ?_
  exact mul_nonneg (Nat.cast_nonneg _)
    (Finset.prod_nonneg fun i _ => mul_nonneg (abs_nonneg _) (Real.exp_pos _).le)

/-- By the Penrose inequality, each Ursell cluster term is bounded by the corresponding
    spanning-tree term. -/
theorem clusterTerm_le_treeTerm (P : PolymerSystem γ) (d : γ → ℝ) (n : ℕ) (x : γ) :
    clusterTerm P d n x ≤ treeTerm P d n x := by
  unfold clusterTerm treeTerm
  refine mul_le_mul_of_nonneg_left ?_ (inv_nonneg.mpr (Nat.cast_nonneg _))
  refine Finset.sum_le_sum fun f _ => ?_
  exact mul_le_mul_of_nonneg_right (penrose_ineq (incompatGraph P x f))
    (Finset.prod_nonneg fun i _ => mul_nonneg (abs_nonneg _) (Real.exp_pos _).le)

/-- Base term: `treeTerm P d 0 x = 1`. -/
theorem treeTerm_zero (P : PolymerSystem γ) (d : γ → ℝ) (x : γ) :
    treeTerm P d 0 x = 1 := by
  unfold treeTerm
  simp only [Nat.factorial_zero, Nat.cast_one, inv_one, one_mul, Finset.univ_unique,
    Finset.sum_singleton, Finset.univ_eq_empty, Finset.prod_empty, mul_one]
  -- On `Fin 1`, the only simple graph is `⊥`, which is a spanning tree.
  have hcard : (spanningTrees (incompatGraph P x (Fin.elim0 : Fin 0 → γ))).card = 1 := by
    classical
    have hset : spanningTrees (incompatGraph P x (Fin.elim0 : Fin 0 → γ)) = {⊥} := by
      ext T
      simp only [spanningTrees, Finset.mem_filter, Finset.mem_univ, true_and,
        Finset.mem_singleton]
      constructor
      · intro _
        ext u v
        simp only [SimpleGraph.bot_adj, iff_false]
        intro h
        exact T.ne_of_adj h (by rw [Fin.eq_zero u, Fin.eq_zero v])
      · rintro rfl
        refine ⟨bot_le, ?_⟩
        rw [SimpleGraph.isTree_iff_connected_and_card]
        refine ⟨SimpleGraph.Connected.mk (fun u v => ?_), by simp⟩
        rw [Fin.eq_zero u, Fin.eq_zero v]
    rw [hset, Finset.card_singleton]
  have hdef : (default : Fin 0 → γ) = Fin.elim0 := funext (fun i => i.elim0)
  rw [hdef]
  exact_mod_cast hcard

/-! ### 4. Rooted tree decomposition and `treeSum_succ_le_exp` (zero `sorry`) -/

/-- The unique path from `0` to `i.succ` in a tree `T` on `Fin (n + 1)` starts with
    an edge `(0, c.succ)`. This returns that first step `c : Fin n`. -/
private noncomputable def treeFirstChild {n : ℕ}
    (T : SimpleGraph (Fin (n + 1))) (hT : T.IsTree) (i : Fin n) : Fin n :=
  let p : T.Walk 0 i.succ := (hT.existsUnique_path 0 i.succ).choose
  let v : Fin (n + 1) := p.getVert 1
  have hv_ne : v ≠ 0 := by
    have hpos : 0 < p.length := by
      cases h : p with
      | cons _ _ => exact Nat.succ_pos _
    have hadj : T.Adj 0 v := by
      have := p.adj_getVert_succ (i := 0) hpos
      simpa [v] using this
    exact (T.ne_of_adj hadj).symm
  v.pred hv_ne

private lemma treeFirstChild_spec {n : ℕ}
    (T : SimpleGraph (Fin (n + 1))) (hT : T.IsTree) (i : Fin n) :
    let p : T.Walk 0 i.succ := (hT.existsUnique_path 0 i.succ).choose
    (treeFirstChild T hT i).succ = p.getVert 1 ∧ T.Adj 0 (treeFirstChild T hT i).succ := by
  let p : T.Walk 0 i.succ := (hT.existsUnique_path 0 i.succ).choose
  have hpos : 0 < p.length := by
    cases h : p with
    | cons _ _ => exact Nat.succ_pos _
  have hadj : T.Adj 0 (p.getVert 1) := by
    have := p.adj_getVert_succ (i := 0) hpos
    simpa using this
  have hsucc : (treeFirstChild T hT i).succ = p.getVert 1 := by
    unfold treeFirstChild
    exact Fin.succ_pred _ (T.ne_of_adj hadj).symm
  exact ⟨hsucc, by rw [hsucc]; exact hadj⟩

private lemma treeFirstChild_of_adj_zero {n : ℕ}
    (T : SimpleGraph (Fin (n + 1))) (hT : T.IsTree) {c : Fin n} (hc : T.Adj 0 c.succ) :
    treeFirstChild T hT c = c := by
  let p : T.Walk 0 c.succ := (hT.existsUnique_path 0 c.succ).choose
  have hp_path : p.IsPath := (hT.existsUnique_path 0 c.succ).choose_spec.1
  let q : T.Walk 0 c.succ := SimpleGraph.Walk.cons hc .nil
  have hq_path : q.IsPath :=
    SimpleGraph.Walk.IsPath.cons SimpleGraph.Walk.IsPath.nil (by simp [Ne.symm (Fin.succ_ne_zero c)])
  have heq : p = q := (hT.existsUnique_path 0 c.succ).unique hp_path hq_path
  have hspec := (treeFirstChild_spec T hT c).1
  change (treeFirstChild T hT c).succ = p.getVert 1 at hspec
  rw [heq] at hspec
  exact Fin.succ_injective _ (by simpa [q] using hspec)

private lemma treeFirstChild_eq_of_adj {n : ℕ}
    (T : SimpleGraph (Fin (n + 1))) (hT : T.IsTree) {i j : Fin n}
    (hij : T.Adj i.succ j.succ) :
    treeFirstChild T hT i = treeFirstChild T hT j := by
  let pi : T.Walk 0 i.succ := (hT.existsUnique_path 0 i.succ).choose
  let pj : T.Walk 0 j.succ := (hT.existsUnique_path 0 j.succ).choose
  have hpi : pi.IsPath := (hT.existsUnique_path 0 i.succ).choose_spec.1
  have hpj : pj.IsPath := (hT.existsUnique_path 0 j.succ).choose_spec.1
  have hi_spec := (treeFirstChild_spec T hT i).1
  have hj_spec := (treeFirstChild_spec T hT j).1
  change (treeFirstChild T hT i).succ = pi.getVert 1 at hi_spec
  change (treeFirstChild T hT j).succ = pj.getVert 1 at hj_spec
  apply Fin.succ_injective
  rw [hi_spec, hj_spec]
  by_cases hmem : j.succ ∈ pi.support
  · have htake_path : (pi.takeUntil j.succ hmem).IsPath := hpi.takeUntil hmem
    have heq : pj = pi.takeUntil j.succ hmem :=
      (hT.existsUnique_path 0 j.succ).unique hpj htake_path
    have hpos : 0 < (pi.takeUntil j.succ hmem).length := by
      cases h : pi.takeUntil j.succ hmem with
      | cons _ _ => exact Nat.succ_pos _
    rw [heq, SimpleGraph.Walk.getVert_takeUntil hmem hpos]
  · have happ_path : (pi.append (SimpleGraph.Walk.cons hij .nil)).IsPath := by
      refine SimpleGraph.Walk.IsPath.mk' ?_
      rw [SimpleGraph.Walk.support_append]
      refine List.nodup_append.mpr ⟨hpi.support_nodup, by simp, ?_⟩
      intro w hw z hz heq
      have hzeq : z = j.succ := by
        simpa [SimpleGraph.Walk.support_cons, SimpleGraph.Walk.support_nil] using hz
      rw [heq, hzeq] at hw
      exact hmem hw
    have heq : pj = pi.append (SimpleGraph.Walk.cons hij .nil) :=
      (hT.existsUnique_path 0 j.succ).unique hpj happ_path
    have hpos : 1 ≤ pi.length := by
      cases h : pi with
      | cons _ _ => exact Nat.succ_pos _
    rw [heq]
    have hidx : 1 < pi.support.length := by
      have := SimpleGraph.Walk.length_support pi; omega
    have h1 := SimpleGraph.Walk.getVert_eq_support_getElem pi hpos
    have h2 : (pi.append (SimpleGraph.Walk.cons hij .nil)).getVert 1 =
        (pi.append (SimpleGraph.Walk.cons hij .nil)).support[1]'(by
          have := SimpleGraph.Walk.length_support (pi.append (SimpleGraph.Walk.cons hij .nil))
          simp only [SimpleGraph.Walk.length_append, SimpleGraph.Walk.length_cons, SimpleGraph.Walk.length_nil] at this ⊢
          omega) :=
      SimpleGraph.Walk.getVert_eq_support_getElem _ (by
        simp only [SimpleGraph.Walk.length_append, SimpleGraph.Walk.length_cons, SimpleGraph.Walk.length_nil]; omega)
    rw [h1, h2]
    have hsupp := SimpleGraph.Walk.support_append pi (SimpleGraph.Walk.cons hij .nil)
    simp only [hsupp, List.getElem_append_left hidx]

private lemma treeFirstChild_path_mem {n : ℕ}
    (T : SimpleGraph (Fin (n + 1))) (hT : T.IsTree) (i : Fin n)
    {k : ℕ} (hk1 : 1 ≤ k) (hk2 : k ≤ (hT.existsUnique_path 0 i.succ).choose.length) :
    let p : T.Walk 0 i.succ := (hT.existsUnique_path 0 i.succ).choose
    ∃ (u : Fin n), p.getVert k = u.succ ∧ treeFirstChild T hT u = treeFirstChild T hT i := by
  let p : T.Walk 0 i.succ := (hT.existsUnique_path 0 i.succ).choose
  have hp : p.IsPath := (hT.existsUnique_path 0 i.succ).choose_spec.1
  have hk2' : k ≤ p.length := hk2
  have hu_ne : p.getVert k ≠ 0 := by
    intro h0
    have h0' : p.getVert 0 = 0 := SimpleGraph.Walk.getVert_zero p
    have hlen_s : p.support.length = p.length + 1 := SimpleGraph.Walk.length_support p
    have hnodup : p.support.Nodup := hp.support_nodup
    have hidx : k < p.support.length := by omega
    have h0_idx : 0 < p.support.length := by omega
    have heq : p.support[k] = p.support[0] := by
      rw [← SimpleGraph.Walk.getVert_eq_support_getElem p (by omega : k ≤ p.length),
          ← SimpleGraph.Walk.getVert_eq_support_getElem p (Nat.zero_le p.length), h0, h0']
    have := (List.Nodup.getElem_inj_iff hnodup).mp heq
    omega
  refine ⟨(p.getVert k).pred hu_ne, (Fin.succ_pred _ hu_ne).symm, ?_⟩
  let u : Fin n := (p.getVert k).pred hu_ne
  have hmem : u.succ ∈ p.support := by
    rw [Fin.succ_pred]
    exact SimpleGraph.Walk.getVert_mem_support p k
  let pu : T.Walk 0 u.succ := (hT.existsUnique_path 0 u.succ).choose
  have hpu : pu.IsPath := (hT.existsUnique_path 0 u.succ).choose_spec.1
  have heq : pu = p.takeUntil u.succ hmem :=
    (hT.existsUnique_path 0 u.succ).unique hpu (hp.takeUntil hmem)
  have hu_spec := (treeFirstChild_spec T hT u).1
  have hi_spec := (treeFirstChild_spec T hT i).1
  change (treeFirstChild T hT u).succ = pu.getVert 1 at hu_spec
  change (treeFirstChild T hT i).succ = p.getVert 1 at hi_spec
  apply Fin.succ_injective
  rw [hu_spec, hi_spec, heq]
  have htake_len : 1 ≤ (p.takeUntil u.succ hmem).length := by
    cases h : p.takeUntil u.succ hmem with
    | cons _ _ => exact Nat.succ_pos _
  exact SimpleGraph.Walk.getVert_takeUntil hmem htake_len

/-- Canonical bijection from a block `B : Finset (Fin n)` with distinguished element `r ∈ B`
    to `Fin (B.card)`: sends `r ↦ 0`, and the remaining elements in increasing order to `1, ...`. -/
private noncomputable def blockEquiv {n : ℕ} (B : Finset (Fin n)) (r : Fin n) (hr : r ∈ B) :
    Fin B.card ≃ {i : Fin n // i ∈ B} :=
  let hcard : (B.erase r).card = B.card - 1 := Finset.card_erase_of_mem hr
  let hpos : 0 < B.card := Finset.card_pos.mpr ⟨r, hr⟩
  let rest : Fin (B.card - 1) ≃ {i : Fin n // i ∈ B.erase r} :=
    ((B.erase r).orderIsoOfFin hcard).toEquiv
  { toFun := fun k =>
      if hk : k.val = 0 then ⟨r, hr⟩
      else
        have hlt : k.val - 1 < B.card - 1 := by omega
        let x := rest ⟨k.val - 1, hlt⟩
        ⟨x.1, Finset.mem_of_mem_erase x.2⟩
    invFun := fun x =>
      if hx : x.1 = r then ⟨0, hpos⟩
      else
        have hmem : x.1 ∈ B.erase r := Finset.mem_erase.mpr ⟨hx, x.2⟩
        let idx := rest.symm ⟨x.1, hmem⟩
        ⟨idx.val + 1, by omega⟩
    left_inv := fun k => by
      by_cases hk : k.val = 0
      · simp [hk, Fin.ext_iff]
      · have hlt : k.val - 1 < B.card - 1 := by omega
        have hne : (rest ⟨k.val - 1, hlt⟩).1 ≠ r :=
          (Finset.mem_erase.mp (rest ⟨k.val - 1, hlt⟩).2).1
        simp only [hk, dite_false, hne, Fin.ext_iff]
        have hsymm : rest.symm ⟨(rest ⟨k.val - 1, hlt⟩).1,
            Finset.mem_erase.mpr ⟨hne, Finset.mem_of_mem_erase (rest ⟨k.val - 1, hlt⟩).2⟩⟩ =
            ⟨k.val - 1, hlt⟩ := rest.symm_apply_apply ⟨k.val - 1, hlt⟩
        have hval := congrArg Fin.val hsymm
        dsimp only at hval
        omega
    right_inv := fun x => by
      by_cases hx : x.1 = r
      · simp [hx, Subtype.ext_iff]
      · have hmem : x.1 ∈ B.erase r := Finset.mem_erase.mpr ⟨hx, x.2⟩
        have hne : (rest.symm ⟨x.1, hmem⟩).val + 1 ≠ 0 := Nat.succ_ne_zero _
        simp only [hx, dite_false, hne, Nat.add_sub_cancel, Subtype.ext_iff]
        have happ : rest ⟨(rest.symm ⟨x.1, hmem⟩).val, (rest.symm ⟨x.1, hmem⟩).isLt⟩ = ⟨x.1, hmem⟩ :=
          rest.apply_symm_apply ⟨x.1, hmem⟩
        exact congrArg Subtype.val happ }

/-- Key counting lemma: for any `m : Fin k → ℕ` with `∑ j, m j = n`, the number of
    assignments `part : Fin n → Fin k` with fiber sizes `∀ j, |part⁻¹(j)| = m j`
    multiplied by `∏ j, (m j)!` is at most `n!`. -/
private lemma card_part_mul_prod_factorial_le {n k : ℕ} (m : Fin k → ℕ)
    (_hm_sum : ∑ j : Fin k, m j = n) :
    letI : DecidablePred (fun part : Fin n → Fin k =>
      ∀ j : Fin k, (Finset.univ.filter (fun i => part i = j)).card = m j) := Classical.decPred _
    (Finset.univ.filter (fun part : Fin n → Fin k =>
      ∀ j : Fin k, (Finset.univ.filter (fun i => part i = j)).card = m j)).card *
      (∏ j : Fin k, (m j).factorial) ≤ n.factorial := by
  classical
  let Parts := Finset.univ.filter (fun part : Fin n → Fin k =>
    ∀ j : Fin k, (Finset.univ.filter (fun i => part i = j)).card = m j)
  -- For each `part ∈ Parts`, the set of permutations `τ : Equiv.Perm (Fin n)` giving
  -- a canonical order within each fiber has cardinality `∏ j, (m j)!`.
  -- Better: assign each `part ∈ Parts` and each fiber-ordering `π : ∀ j, Equiv.Perm (Fin (m j))`
  -- to a unique permutation of `Fin n` (given a fixed reference partition `part₀`).
  have hcard_blocks : ∀ (part : Fin n → Fin k), part ∈ Parts →
      (Finset.univ.filter (fun τ : Equiv.Perm (Fin n) =>
        ∀ i : Fin n, part (τ i) = part i)).card = ∏ j : Fin k, (m j).factorial := by
    intro part hpart
    have hcard_fib : ∀ j : Fin k, (Finset.univ.filter (fun i => part i = j)).card = m j :=
      (Finset.mem_filter.mp hpart).2
    let e : (∀ j : Fin k, Equiv.Perm {i : Fin n // part i = j}) ≃
        {τ : Equiv.Perm (Fin n) // ∀ i : Fin n, part (τ i) = part i} :=
      { toFun := fun f =>
          ⟨{ toFun := fun i => (f (part i) ⟨i, rfl⟩).1
             invFun := fun i => ((f (part i)).symm ⟨i, rfl⟩).1
             left_inv := fun i => by
               dsimp only
               have h1 : part ((f (part i) ⟨i, rfl⟩).1) = part i := (f (part i) ⟨i, rfl⟩).2
               have hgen : ∀ (j₁ j₂ : Fin k) (hj : j₁ = j₂) (x : {i_1 // part i_1 = j₁}) (y : {i_1 // part i_1 = j₂}),
                   x.1 = y.1 → ((f j₁).symm x).1 = ((f j₂).symm y).1 := by
                 rintro _ _ rfl x y hxy; have : x = y := Subtype.ext hxy; rw [this]
               rw [hgen (part ((f (part i) ⟨i, rfl⟩).1)) (part i) h1 _ ((f (part i)) ⟨i, rfl⟩) rfl]
               exact congrArg Subtype.val ((f (part i)).symm_apply_apply ⟨i, rfl⟩)
             right_inv := fun i => by
               dsimp only
               have h1 : part (((f (part i)).symm ⟨i, rfl⟩).1) = part i :=
                 ((f (part i)).symm ⟨i, rfl⟩).2
               have hgen : ∀ (j₁ j₂ : Fin k) (hj : j₁ = j₂) (x : {i_1 // part i_1 = j₁}) (y : {i_1 // part i_1 = j₂}),
                   x.1 = y.1 → (f j₁ x).1 = (f j₂ y).1 := by
                 rintro _ _ rfl x y hxy; have : x = y := Subtype.ext hxy; rw [this]
               rw [hgen (part (((f (part i)).symm ⟨i, rfl⟩).1)) (part i) h1 _ ((f (part i)).symm ⟨i, rfl⟩) rfl]
               exact congrArg Subtype.val ((f (part i)).apply_symm_apply ⟨i, rfl⟩) },
           fun i => (f (part i) ⟨i, rfl⟩).2⟩
        invFun := fun ⟨τ, hτ⟩ j =>
          { toFun := fun x => ⟨τ x.1, (hτ x.1).trans x.2⟩
            invFun := fun x => ⟨τ.symm x.1, by
              have h1 := hτ (τ.symm x.1)
              simp only [Equiv.apply_symm_apply] at h1
              exact h1.symm.trans x.2⟩
            left_inv := fun x => Subtype.ext (τ.symm_apply_apply x.1)
            right_inv := fun x => Subtype.ext (τ.apply_symm_apply x.1) }
        left_inv := fun f => by
          funext j; ext x
          apply congrArg Fin.val
          change ((f (part x.1)) ⟨x.1, rfl⟩).1 = (f j x).1
          have : ∀ (j₁ j₂ : Fin k) (hj : j₁ = j₂) (a : {i // part i = j₁}) (b : {i // part i = j₂}),
              a.1 = b.1 → (f j₁ a).1 = (f j₂ b).1 := by
            rintro _ _ rfl a b hab; have : a = b := Subtype.ext hab; rw [this]
          exact this (part x.1) j x.2 ⟨x.1, rfl⟩ x rfl
        right_inv := fun ⟨τ, hτ⟩ => by
          ext i; rfl }
    have hc1 := Fintype.card_congr e
    rw [Fintype.card_pi, Fintype.card_subtype] at hc1
    rw [← hc1]
    refine Finset.prod_congr rfl fun j _ => ?_
    rw [Fintype.card_perm, Fintype.card_subtype, hcard_fib j]
  -- If `Parts` is empty, the inequality is trivial.
  by_cases hne : Parts.Nonempty
  · obtain ⟨part₀, hpart₀⟩ := hne
    have hbij_le : Parts.card * (∏ j : Fin k, (m j).factorial) ≤
        Fintype.card (Equiv.Perm (Fin n)) := by
      -- Map each `part ∈ Parts` to the non-empty fiber `{τ | part₀ ∘ τ = part}` in `Perm (Fin n)`.
      have hfib_card : ∀ part ∈ Parts,
          (Finset.univ.filter (fun τ : Equiv.Perm (Fin n) =>
            ∀ i : Fin n, part₀ (τ i) = part i)).card = ∏ j : Fin k, (m j).factorial := by
        intro part hpart
        -- There exists a permutation `σ` with `part₀ ∘ σ = part` (biject each fiber `j`).
        have hcf0 : ∀ j : Fin k, (Finset.univ.filter (fun i => part₀ i = j)).card = m j :=
          (Finset.mem_filter.mp hpart₀).2
        have hcf : ∀ j : Fin k, (Finset.univ.filter (fun i => part i = j)).card = m j :=
          (Finset.mem_filter.mp hpart).2
        have hfib_equiv : ∀ j : Fin k,
            {i : Fin n // part i = j} ≃ {i : Fin n // part₀ i = j} := fun j =>
          Fintype.equivOfCardEq (by
            rw [Fintype.card_subtype, Fintype.card_subtype, hcf j, hcf0 j])
        let σ : Equiv.Perm (Fin n) :=
          { toFun := fun i => (hfib_equiv (part i) ⟨i, rfl⟩).1
            invFun := fun i => ((hfib_equiv (part₀ i)).symm ⟨i, rfl⟩).1
            left_inv := fun i => by
              dsimp only
              have h1 : part₀ ((hfib_equiv (part i) ⟨i, rfl⟩).1) = part i :=
                (hfib_equiv (part i) ⟨i, rfl⟩).2
              have hgen : ∀ (j₁ j₂ : Fin k) (hj : j₁ = j₂) (x : {i_1 // part₀ i_1 = j₁}) (y : {i_1 // part₀ i_1 = j₂}),
                  x.1 = y.1 → ((hfib_equiv j₁).symm x).1 = ((hfib_equiv j₂).symm y).1 := by
                rintro _ _ rfl x y hxy; have : x = y := Subtype.ext hxy; rw [this]
              rw [hgen (part₀ ((hfib_equiv (part i) ⟨i, rfl⟩).1)) (part i) h1 _ (hfib_equiv (part i) ⟨i, rfl⟩) rfl]
              exact congrArg Subtype.val ((hfib_equiv (part i)).symm_apply_apply ⟨i, rfl⟩)
            right_inv := fun i => by
              dsimp only
              have h1 : part (((hfib_equiv (part₀ i)).symm ⟨i, rfl⟩).1) = part₀ i :=
                ((hfib_equiv (part₀ i)).symm ⟨i, rfl⟩).2
              have hgen : ∀ (j₁ j₂ : Fin k) (hj : j₁ = j₂) (x : {i_1 // part i_1 = j₁}) (y : {i_1 // part i_1 = j₂}),
                  x.1 = y.1 → (hfib_equiv j₁ x).1 = (hfib_equiv j₂ y).1 := by
                rintro _ _ rfl x y hxy; have : x = y := Subtype.ext hxy; rw [this]
              rw [hgen (part (((hfib_equiv (part₀ i)).symm ⟨i, rfl⟩).1)) (part₀ i) h1 _ ((hfib_equiv (part₀ i)).symm ⟨i, rfl⟩) rfl]
              exact congrArg Subtype.val ((hfib_equiv (part₀ i)).apply_symm_apply ⟨i, rfl⟩) }
        have hσ : ∀ i : Fin n, part₀ (σ i) = part i :=
          fun i => (hfib_equiv (part i) ⟨i, rfl⟩).2
        rw [← hcard_blocks part₀ hpart₀]
        refine Finset.card_bij (fun τ _ => τ * σ⁻¹) ?_ ?_ ?_
        · intro τ hτ
          have hτ' : ∀ i, part₀ (τ i) = part i := (Finset.mem_filter.mp hτ).2
          refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun i => ?_⟩
          have := hτ' (σ⁻¹ i)
          have hσi : part₀ i = part (σ⁻¹ i) := by
            have := hσ (σ⁻¹ i)
            simpa using this
          exact this.trans hσi.symm
        · intro τ₁ _ τ₂ _ heq
          exact mul_right_cancel heq
        · intro ρ hρ
          have hρ' : ∀ i, part₀ (ρ i) = part₀ i := (Finset.mem_filter.mp hρ).2
          refine ⟨ρ * σ, ?_, by simp⟩
          refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun i => ?_⟩
          exact (hρ' (σ i)).trans (hσ i)
      calc Parts.card * ∏ j : Fin k, (m j).factorial
          = ∑ _part ∈ Parts, ∏ j : Fin k, (m j).factorial := by simp
        _ = ∑ part ∈ Parts, (Finset.univ.filter (fun τ : Equiv.Perm (Fin n) =>
              ∀ i : Fin n, part₀ (τ i) = part i)).card :=
            Finset.sum_congr rfl fun part hpart => (hfib_card part hpart).symm
        _ = (Parts.biUnion (fun part => Finset.univ.filter (fun τ : Equiv.Perm (Fin n) =>
              ∀ i : Fin n, part₀ (τ i) = part i))).card := by
            rw [Finset.card_biUnion]
            intro p₁ _ p₂ _ hne
            change Disjoint _ _
            rw [Finset.disjoint_left]
            intro τ h1 h2
            apply hne
            ext i
            exact congrArg Fin.val (((Finset.mem_filter.mp h1).2 i).symm.trans ((Finset.mem_filter.mp h2).2 i))
        _ ≤ (Finset.univ : Finset (Equiv.Perm (Fin n))).card :=
            Finset.card_le_card (Finset.subset_univ _)
        _ = Fintype.card (Equiv.Perm (Fin n)) := rfl
    convert (by simpa [Fintype.card_perm] using hbij_le :
      Parts.card * (∏ j : Fin k, (m j).factorial) ≤ n.factorial) using 2
    exact congrArg Finset.card (by ext p; simp [Parts])
  · convert (by
      rw [Finset.not_nonempty_iff_eq_empty.mp hne, Finset.card_empty, zero_mul]
      exact Nat.zero_le _ :
      Parts.card * (∏ j : Fin k, (m j).factorial) ≤ n.factorial) using 2
    exact congrArg Finset.card (by ext p; simp [Parts])

set_option maxHeartbeats 400000 in
/-- Key combinatorial recursion for `treeSum`:
    for every `N : ℕ` and every `x : γ`,
    `treeSum P d (N + 1) x ≤ exp (∑ y with incompat x y, |w y| * exp (d y) * treeSum P d N y)`.

    Proved by decomposing every spanning tree `T` on `Fin (n + 1)` (`1 ≤ n ≤ N + 1`)
    with `deg_T(0) = k` into its `k` child components via `treeFirstChild` and
    counting the `k!` permutations of those components. -/
theorem treeSum_succ_le_exp (P : PolymerSystem γ) (d : γ → ℝ) (N : ℕ) (x : γ) :
    treeSum P d (N + 1) x ≤
      Real.exp (∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
        |P.w y| * Real.exp (d y) * treeSum P d N y) := by
  classical
  let wt : γ → ℝ := fun y => |P.w y| * Real.exp (d y)
  have hwt_nonneg : ∀ y, 0 ≤ wt y := fun y =>
    mul_nonneg (abs_nonneg _) (Real.exp_pos _).le
  let nbrs : Finset γ := Finset.univ.filter (fun y => P.incompat x y)
  let S : ℝ := ∑ y ∈ nbrs, wt y * treeSum P d N y
  have hS_nonneg : 0 ≤ S := Finset.sum_nonneg fun y _ =>
    mul_nonneg (hwt_nonneg y) (Finset.sum_nonneg fun n _ => treeTerm_nonneg P d n y)
  -- Helper: weight of a fixed `(n, k)` decomposition with given component sizes `m`.
  let sizeTerm (k : ℕ) (m : Fin k → ℕ) : ℝ :=
    ∏ j : Fin k, (∑ y ∈ nbrs, wt y * treeTerm P d (m j - 1) y)
  -- Step 1: Bound `treeTerm P d n x` (for `n ≥ 1`) by summing over `k = deg_T(0) ∈ [1, n]`.
  have hterm_le : ∀ n : ℕ, 1 ≤ n →
      treeTerm P d n x ≤
        ∑ k ∈ Finset.range n,
          (((k + 1).factorial : ℝ)⁻¹) *
            ∑ m ∈ (Finset.univ : Finset (Fin (k + 1) → Fin n)).filter
              (fun m => ∑ j, ((m j).val + 1) = n),
              sizeTerm (k + 1) (fun j => (m j).val + 1) := by
    intro n hn
    -- Define the finite set of pairs `(f, T)` with `T` a spanning tree of `incompatGraph P x f`.
    let FT := Σ f : Fin n → γ, {T : SimpleGraph (Fin (n + 1)) // T ∈ spanningTrees (incompatGraph P x f)}
    let deg0 (p : FT) : ℕ := (Finset.univ.filter (fun i : Fin n => p.2.1.Adj 0 i.succ)).card
    have hdeg_bounds : ∀ p : FT, 1 ≤ deg0 p ∧ deg0 p ≤ n := by
      intro p
      have hTt : p.2.1.IsTree := (by simpa [spanningTrees] using p.2.2 : _ ∧ p.2.1.IsTree).2
      refine ⟨?_, ?_⟩
      · have i0 : Fin n := ⟨0, hn⟩
        let c := treeFirstChild p.2.1 hTt i0
        exact Finset.card_pos.mpr ⟨c, Finset.mem_filter.mpr ⟨Finset.mem_univ _, (treeFirstChild_spec p.2.1 hTt i0).2⟩⟩
      · calc deg0 p ≤ (Finset.univ : Finset (Fin n)).card := Finset.card_filter_le _ _
          _ = n := Fintype.card_fin n
    -- Rewrite `treeTerm P d n x` as a sum over `p : FT` partitioned by `deg0 p - 1 ∈ range n`.
    have hsum_eq :
        treeTerm P d n x =
        ((n.factorial : ℝ)⁻¹) *
          ∑ k ∈ Finset.range n,
            ∑ p ∈ Finset.univ.filter (fun p : FT => deg0 p = k + 1),
              ∏ i : Fin n, wt (p.1 i) := by
      unfold treeTerm
      congr 1
      have hsig :
          ∑ f : Fin n → γ, ((spanningTrees (incompatGraph P x f)).card : ℝ) * ∏ i, wt (f i) =
          ∑ p : FT, ∏ i : Fin n, wt (p.1 i) := by
        calc ∑ f : Fin n → γ, ((spanningTrees (incompatGraph P x f)).card : ℝ) * ∏ i, wt (f i)
            = ∑ f : Fin n → γ, ∑ _T : {T : SimpleGraph (Fin (n + 1)) //
                T ∈ spanningTrees (incompatGraph P x f)}, ∏ i, wt (f i) := by
              refine Finset.sum_congr rfl fun f _ => ?_
              simp [Finset.sum_const, nsmul_eq_mul]
          _ = ∑ p : FT, ∏ i : Fin n, wt (p.1 i) := by
              exact (Fintype.sum_sigma (f := fun p : FT => ∏ i : Fin n, wt (p.1 i))).symm
      rw [hsig]
      symm
      rw [← Finset.sum_biUnion]
      · refine Finset.sum_congr ?_ fun _ _ => rfl
        ext p
        simp only [Finset.mem_biUnion, Finset.mem_range, Finset.mem_filter, Finset.mem_univ, true_and]
        constructor
        · intro _; exact True.intro
        · intro _
          have ⟨h1, h2⟩ := hdeg_bounds p
          exact ⟨deg0 p - 1, by omega, by omega⟩
      · intro k₁ _ k₂ _ hne
        change Disjoint _ _
        rw [Finset.disjoint_left]
        intro p h1 h2
        have e1 := (Finset.mem_filter.mp h1).2
        have e2 := (Finset.mem_filter.mp h2).2
        omega
    rw [hsum_eq, Finset.mul_sum]
    refine Finset.sum_le_sum fun k _ => ?_
    let K := k + 1
    let FTK := Finset.univ.filter (fun p : FT => deg0 p = K)
    let MSet := (Finset.univ : Finset (Fin K → Fin n)).filter
      (fun m => ∑ j, ((m j).val + 1) = n)
    -- Show `K! * ∑ p ∈ FTK, ∏ i, wt (p.1 i) ≤ n! * ∑ m ∈ MSet, sizeTerm K (fun j => m j + 1)`.
    have hmain_k :
        (K.factorial : ℝ) * ∑ p ∈ FTK, ∏ i : Fin n, wt (p.1 i) ≤
        (n.factorial : ℝ) * ∑ m ∈ MSet, sizeTerm K (fun j => (m j).val + 1) := by
      -- Express the RHS as a sum over all decompositions `(m, part, child, y, g, Tsub)`.
      let PartSet (m : Fin K → ℕ) :=
        Finset.univ.filter (fun part : Fin n → Fin K =>
          ∀ j : Fin K, (Finset.univ.filter (fun i => part i = j)).card = m j)
      let ChildSet (part : Fin n → Fin K) :=
        Finset.univ.filter (fun child : Fin K → Fin n => ∀ j : Fin K, part (child j) = j)
      -- Type of a single component payload of size `sz` (with `sz = r + 1`).
      let Comp (r : ℕ) := Σ y : {y : γ // P.incompat x y},
        Σ g : Fin r → γ, {T : SimpleGraph (Fin (r + 1)) // T ∈ spanningTrees (incompatGraph P y.1 g)}
      let Decomp (m : Fin K → Fin n) :=
        Σ (part : {part : Fin n → Fin K // part ∈ PartSet (fun j => (m j).val + 1)}),
        Σ (child : {child : Fin K → Fin n // child ∈ ChildSet part.1}),
          ∀ j : Fin K, Comp (m j).val
      let dwt {m : Fin K → Fin n} (D : Decomp m) : ℝ :=
        ∏ j : Fin K, (wt (D.2.2 j).1.1 * ∏ i : Fin (m j).val, wt ((D.2.2 j).2.1 i))
      -- Total weight of `Decomp m` equals `n! * sizeTerm K (fun j => m j + 1)` (actually `≤`).
      have hdecomp_le : ∀ m ∈ MSet,
          ∑ D : Decomp m, dwt D ≤ (n.factorial : ℝ) * sizeTerm K (fun j => (m j).val + 1) := by
        intro m hm
        have hm_sum : ∑ j : Fin K, ((m j).val + 1) = n := (Finset.mem_filter.mp hm).2
        have hcomp_sum : ∀ r : ℕ,
            ∑ c : Comp r, (wt c.1.1 * ∏ i : Fin r, wt (c.2.1 i)) =
            (r.factorial : ℝ) * ∑ y ∈ nbrs, wt y * treeTerm P d r y := by
          intro r
          rw [Fintype.sum_sigma]
          have hinner : ∀ y : {y : γ // P.incompat x y},
              ∑ gp : (Σ g : Fin r → γ, {T : SimpleGraph (Fin (r + 1)) //
                T ∈ spanningTrees (incompatGraph P y.1 g)}),
                wt y.1 * ∏ i : Fin r, wt (gp.1 i) =
              (r.factorial : ℝ) * (wt y.1 * treeTerm P d r y.1) := by
            intro y
            unfold treeTerm
            have hfac_ne : (r.factorial : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero r)
            rw [Fintype.sum_sigma]
            have : ∑ g : Fin r → γ, ∑ _T : {T : SimpleGraph (Fin (r + 1)) //
                T ∈ spanningTrees (incompatGraph P y.1 g)},
                wt y.1 * ∏ i : Fin r, wt (g i) =
                wt y.1 * ∑ g : Fin r → γ,
                  ((spanningTrees (incompatGraph P y.1 g)).card : ℝ) * ∏ i : Fin r, wt (g i) := by
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl fun g _ => ?_
              simp [Finset.sum_const, nsmul_eq_mul, mul_left_comm]
            rw [this]
            change wt y.1 * ∑ g : Fin r → γ, ((spanningTrees (incompatGraph P y.1 g)).card : ℝ) * ∏ i : Fin r, wt (g i) =
              (r.factorial : ℝ) * (wt y.1 * ((r.factorial : ℝ)⁻¹ * ∑ g : Fin r → γ,
                ((spanningTrees (incompatGraph P y.1 g)).card : ℝ) * ∏ i : Fin r, wt (g i)))
            field_simp [hfac_ne]
          simp_rw [hinner, ← Finset.mul_sum]
          congr 1
          refine (Finset.sum_bij (s := Finset.univ) (t := nbrs.attach)
            (g := fun y : {y // y ∈ nbrs} => wt y.1 * treeTerm P d r y.1)
            (fun y _ => ⟨y.1, Finset.mem_filter.mpr ⟨Finset.mem_univ _, y.2⟩⟩)
            (fun _ _ => Finset.mem_univ _)
            (fun _ _ _ _ h => Subtype.ext (by simpa using congrArg Subtype.val h))
            (fun y _ => ⟨⟨y.1, (Finset.mem_filter.mp y.2).2⟩, Finset.mem_univ _, rfl⟩)
            (fun _ _ => rfl)).trans ?_
          exact Finset.sum_attach nbrs (fun y => wt y * treeTerm P d r y)
        have hsum_d :
            ∑ D : Decomp m, dwt D =
            ((PartSet (fun j => (m j).val + 1)).card : ℝ) *
              (∏ j : Fin K, (((m j).val + 1 : ℕ) : ℝ)) *
              (∏ j : Fin K, (((m j).val).factorial : ℝ)) *
              sizeTerm K (fun j => (m j).val + 1) := by
          rw [Fintype.sum_sigma]
          have hstep1 : ∀ part : {part : Fin n → Fin K // part ∈ PartSet (fun j => (m j).val + 1)},
              ∑ ch : {child : Fin K → Fin n // child ∈ ChildSet part.1},
                ∑ cs : (∀ j : Fin K, Comp (m j).val),
                  ∏ j : Fin K, (wt (cs j).1.1 * ∏ i : Fin (m j).val, wt ((cs j).2.1 i)) =
              (∏ j : Fin K, (((m j).val + 1 : ℕ) : ℝ)) *
                (∏ j : Fin K, (((m j).val).factorial : ℝ)) *
                sizeTerm K (fun j => (m j).val + 1) := by
            intro part
            have hprod_cs :
                ∑ cs : (∀ j : Fin K, Comp (m j).val),
                  ∏ j : Fin K, (wt (cs j).1.1 * ∏ i : Fin (m j).val, wt ((cs j).2.1 i)) =
                ∏ j : Fin K, ∑ c : Comp (m j).val, (wt c.1.1 * ∏ i : Fin (m j).val, wt (c.2.1 i)) :=
              (Fintype.prod_sum (fun j (c : Comp (m j).val) =>
                wt c.1.1 * ∏ i : Fin (m j).val, wt (c.2.1 i))).symm
            rw [hprod_cs]
            simp_rw [hcomp_sum, Finset.prod_mul_distrib]
            have hcard_ch : (ChildSet part.1).card = ∏ j : Fin K, ((m j).val + 1) := by
              let e : (∀ j : Fin K, {i : Fin n // part.1 i = j}) ≃
                  {child : Fin K → Fin n // child ∈ ChildSet part.1} :=
                { toFun := fun f => ⟨fun j => (f j).1, Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun j => (f j).2⟩⟩
                  invFun := fun ⟨ch, hch⟩ j => ⟨ch j, (Finset.mem_filter.mp hch).2 j⟩
                  left_inv := fun _ => rfl
                  right_inv := fun _ => rfl }
              have hc := Fintype.card_congr e
              rw [Fintype.card_pi] at hc
              have hc2 : Fintype.card {child : Fin K → Fin n // child ∈ ChildSet part.1} =
                  (ChildSet part.1).card := Fintype.card_coe _
              rw [hc2] at hc
              rw [← hc]
              refine Finset.prod_congr rfl fun j _ => ?_
              rw [Fintype.card_subtype]
              exact (Finset.mem_filter.mp part.2).2 j
            simp only [Finset.sum_const, Finset.card_univ, Fintype.card_coe, hcard_ch,
              nsmul_eq_mul, Nat.cast_prod, mul_assoc]
            simp only [sizeTerm, Nat.add_sub_cancel]
          simp_rw [Fintype.sum_sigma]
          rw [Fintype.sum_congr _ _ hstep1]
          simp [Finset.sum_const, nsmul_eq_mul, mul_assoc]
        rw [hsum_d]
        have hfact_eq :
            (∏ j : Fin K, (((m j).val + 1 : ℕ) : ℝ)) *
              (∏ j : Fin K, (((m j).val).factorial : ℝ)) =
            (∏ j : Fin K, (((m j).val + 1).factorial : ℝ)) := by
          rw [← Finset.prod_mul_distrib]
          refine Finset.prod_congr rfl fun j _ => ?_
          rw [Nat.factorial_succ, Nat.cast_mul]
        have hcnt := card_part_mul_prod_factorial_le (fun j => (m j).val + 1) hm_sum
        have hcntR : ((PartSet (fun j => (m j).val + 1)).card : ℝ) *
            (∏ j : Fin K, (((m j).val + 1).factorial : ℝ)) ≤ (n.factorial : ℝ) := by
          have hnat : (PartSet (fun j => (m j).val + 1)).card *
              (∏ j : Fin K, ((m j).val + 1).factorial) ≤ n.factorial := by
            convert hcnt using 2
            congr 1
            ext part
            simp [PartSet]
          exact_mod_cast hnat
        have hst_nn : 0 ≤ sizeTerm K (fun j => (m j).val + 1) :=
          Finset.prod_nonneg fun j _ => Finset.sum_nonneg fun y _ =>
            mul_nonneg (hwt_nonneg y) (treeTerm_nonneg P d _ y)
        calc ((PartSet (fun j => (m j).val + 1)).card : ℝ) *
              (∏ j : Fin K, (((m j).val + 1 : ℕ) : ℝ)) *
              (∏ j : Fin K, (((m j).val).factorial : ℝ)) *
              sizeTerm K (fun j => (m j).val + 1)
            = (((PartSet (fun j => (m j).val + 1)).card : ℝ) *
                (∏ j : Fin K, (((m j).val + 1).factorial : ℝ))) *
                sizeTerm K (fun j => (m j).val + 1) := by
              rw [mul_assoc ((PartSet _).card : ℝ), hfact_eq]
          _ ≤ (n.factorial : ℝ) * sizeTerm K (fun j => (m j).val + 1) :=
              mul_le_mul_of_nonneg_right hcntR hst_nn
      -- Build the weight-preserving injection from `FTK × Perm (Fin K)` into `Σ m ∈ MSet, Decomp m`.
      let AllD := Σ m : {m : Fin K → Fin n // m ∈ MSet}, Decomp m.1
      let Src := {p : FT // p ∈ FTK} × Equiv.Perm (Fin K)
      -- Construct `decomp : Src → AllD` using `treeFirstChild` and `blockEquiv`.
      have hsrc_to_allD : ∃ (φ : Src → AllD), Function.Injective φ ∧
          ∀ s : Src, dwt (φ s).2 = ∏ i : Fin n, wt (s.1.1.1 i) := by
        -- For each `p ∈ FTK`, enumerate the `K` children of `0` via `orderIsoOfFin`.
        let childFinset (p : FT) : Finset (Fin n) :=
          Finset.univ.filter (fun i : Fin n => p.2.1.Adj 0 i.succ)
        let sortedChild (p : {p : FT // p ∈ FTK}) : Fin K ≃o {i : Fin n // i ∈ childFinset p.1} :=
          (childFinset p.1).orderIsoOfFin (Finset.mem_filter.mp p.2).2
        let ch (s : Src) (j : Fin K) : Fin n := (sortedChild s.1 (s.2 j)).1
        let partFn (s : Src) (i : Fin n) : Fin K :=
          let p := s.1.1
          have hTt : p.2.1.IsTree := (by simpa [spanningTrees] using p.2.2 : _ ∧ p.2.1.IsTree).2
          have hmem : treeFirstChild p.2.1 hTt i ∈ childFinset p :=
            Finset.mem_filter.mpr ⟨Finset.mem_univ _, (treeFirstChild_spec p.2.1 hTt i).2⟩
          s.2.symm ((sortedChild s.1).symm ⟨treeFirstChild p.2.1 hTt i, hmem⟩)
        have hch_mem : ∀ s j, partFn s (ch s j) = j := by
          intro s j
          have hTt : s.1.1.2.1.IsTree :=
            (by simpa [spanningTrees] using s.1.1.2.2 : _ ∧ s.1.1.2.1.IsTree).2
          have hadj : s.1.1.2.1.Adj 0 (ch s j).succ :=
            (Finset.mem_filter.mp (sortedChild s.1 (s.2 j)).2).2
          have hfc : treeFirstChild s.1.1.2.1 hTt (ch s j) = ch s j :=
            treeFirstChild_of_adj_zero s.1.1.2.1 hTt hadj
          change s.2.symm ((sortedChild s.1).symm ⟨treeFirstChild s.1.1.2.1 hTt (ch s j), _⟩) = j
          have heq_sub : (⟨treeFirstChild s.1.1.2.1 hTt (ch s j),
              Finset.mem_filter.mpr ⟨Finset.mem_univ _, (treeFirstChild_spec s.1.1.2.1 hTt (ch s j)).2⟩⟩ :
              {i : Fin n // i ∈ childFinset s.1.1}) = sortedChild s.1 (s.2 j) :=
            Subtype.ext hfc
          rw [heq_sub, OrderIso.symm_apply_apply, Equiv.symm_apply_apply]
        let fib (s : Src) (j : Fin K) : Finset (Fin n) :=
          Finset.univ.filter (fun i : Fin n => partFn s i = j)
        have hfib_pos : ∀ s j, 1 ≤ (fib s j).card := fun s j =>
          Finset.card_pos.mpr ⟨ch s j, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hch_mem s j⟩⟩
        have hfib_sum : ∀ s, ∑ j : Fin K, (fib s j).card = n := by
          intro s
          have h := Finset.card_biUnion (s := Finset.univ) (t := fib s) (by
            intro j₁ _ j₂ _ hne
            change Disjoint _ _
            rw [Finset.disjoint_left]
            intro i h1 h2
            exact hne ((Finset.mem_filter.mp h1).2.symm.trans (Finset.mem_filter.mp h2).2))
          have huniv : Finset.univ.biUnion (fib s) = Finset.univ := by
            ext i; simp [fib]
          rw [huniv, Finset.card_fin] at h
          exact h.symm
        let mFn (s : Src) (j : Fin K) : Fin n :=
          ⟨(fib s j).card - 1, by
            have hle : (fib s j).card ≤ ∑ j' : Fin K, (fib s j').card :=
              Finset.single_le_sum (f := fun j' => (fib s j').card) (fun _ _ => Nat.zero_le _) (Finset.mem_univ j)
            have := hfib_pos s j
            have := hfib_sum s
            omega⟩
        have hm_mem : ∀ s, mFn s ∈ MSet := by
          intro s
          refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
          have : ∑ j : Fin K, ((mFn s j).val + 1) = ∑ j : Fin K, (fib s j).card :=
            Finset.sum_congr rfl fun j _ => Nat.sub_add_cancel (hfib_pos s j)
          rw [this, hfib_sum s]
        let be (s : Src) (j : Fin K) : Fin (fib s j).card ≃ {i : Fin n // i ∈ fib s j} :=
          blockEquiv (fib s j) (ch s j) (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hch_mem s j⟩)
        let be' (s : Src) (j : Fin K) : Fin ((mFn s j).val + 1) ≃ {i : Fin n // i ∈ fib s j} :=
          (finCongr (Nat.sub_add_cancel (hfib_pos s j))).trans (be s j)
        let compOf (s : Src) (j : Fin K) : Comp (mFn s j).val :=
          let p := s.1.1
          have hTt : p.2.1.IsTree := (by simpa [spanningTrees] using p.2.2 : _ ∧ p.2.1.IsTree).2
          have hTG : p.2.1 ≤ incompatGraph P x p.1 :=
            (by simpa [spanningTrees] using p.2.2 : p.2.1 ≤ _ ∧ _).1
          let y : {y : γ // P.incompat x y} :=
            ⟨p.1 (ch s j), (hTG (Finset.mem_filter.mp (sortedChild s.1 (s.2 j)).2).2).2⟩
          let g : Fin (mFn s j).val → γ := fun r => p.1 (be' s j r.succ).1
          let Tj : SimpleGraph (Fin ((mFn s j).val + 1)) :=
            { Adj := fun u v => p.2.1.Adj (be' s j u).1.succ (be' s j v).1.succ
              symm := ⟨fun _ _ h => h.symm⟩
              loopless := ⟨fun _ h => p.2.1.loopless.irrefl _ h⟩ }
          have hcons_eq : ∀ u : Fin ((mFn s j).val + 1),
              Fin.cons (α := fun _ => γ) y.1 g u = p.1 (be' s j u).1 := by
            intro u
            refine Fin.cases ?_ ?_ u
            · simp only [Fin.cons_zero]
              have : (be' s j 0).1 = ch s j := by
                change (be s j ⟨0, hfib_pos s j⟩).1 = ch s j
                simp [be, blockEquiv]
              rw [this]
            · intro r; simp [g]
          have hTj_le : Tj ≤ incompatGraph P y.1 g := by
            intro u v huv
            have hinc := hTG huv
            refine ⟨fun heq => p.2.1.ne_of_adj huv (by rw [heq]), ?_⟩
            rw [hcons_eq u, hcons_eq v]
            exact hinc.2
          have hTj_conn : Tj.Connected := by
            refine SimpleGraph.Connected.mk ?_
            have hreach0 : ∀ u : Fin ((mFn s j).val + 1), Tj.Reachable 0 u := by
              intro u
              let ui := (be' s j u).1
              have hui_part : partFn s ui = j := (Finset.mem_filter.mp (be' s j u).2).2
              let wp : p.2.1.Walk 0 ui.succ := (hTt.existsUnique_path 0 ui.succ).choose
              have hch_eq : treeFirstChild p.2.1 hTt ui = ch s j := by
                have hmem : treeFirstChild p.2.1 hTt ui ∈ childFinset p :=
                  Finset.mem_filter.mpr ⟨Finset.mem_univ _, (treeFirstChild_spec p.2.1 hTt ui).2⟩
                have h1 : s.2.symm ((sortedChild s.1).symm ⟨treeFirstChild p.2.1 hTt ui, hmem⟩) = j :=
                  hui_part
                have h2 : (sortedChild s.1).symm ⟨treeFirstChild p.2.1 hTt ui, hmem⟩ = s.2 j :=
                  s.2.symm_apply_eq.mp h1
                have h3 : (⟨treeFirstChild p.2.1 hTt ui, hmem⟩ : {i // i ∈ childFinset p}) =
                    sortedChild s.1 (s.2 j) := (sortedChild s.1).symm_apply_eq.mp h2
                exact congrArg Subtype.val h3
              have hlen_pos : 1 ≤ wp.length := by
                cases h : wp with
                | cons _ _ => exact Nat.succ_pos _
              have hstep_walk : ∀ t : ℕ, (ht1 : 1 ≤ t) → (ht2 : t ≤ wp.length) →
                  ∃ v : Fin ((mFn s j).val + 1), (be' s j v).1.succ = wp.getVert t ∧ Tj.Reachable 0 v := by
                intro t ht1 ht2
                induction t with
                | zero => omega
                | succ t' ih =>
                  by_cases ht0 : t' = 0
                  · subst ht0
                    refine ⟨0, ?_, SimpleGraph.Reachable.refl 0⟩
                    have h0val : (be' s j 0).1 = ch s j := by
                      change (be s j ⟨0, hfib_pos s j⟩).1 = ch s j; simp [be, blockEquiv]
                    rw [h0val, ← hch_eq]
                    exact (treeFirstChild_spec p.2.1 hTt ui).1
                  · obtain ⟨v', hv'_eq, hv'_reach⟩ := ih (by omega) (by omega)
                    obtain ⟨u_next, hu_eq, hu_fc⟩ := treeFirstChild_path_mem p.2.1 hTt ui (by omega) ht2
                    have hu_part : partFn s u_next = j := by
                      have hmem_next : treeFirstChild p.2.1 hTt u_next ∈ childFinset p :=
                        Finset.mem_filter.mpr ⟨Finset.mem_univ _, (treeFirstChild_spec p.2.1 hTt u_next).2⟩
                      change s.2.symm ((sortedChild s.1).symm ⟨treeFirstChild p.2.1 hTt u_next, hmem_next⟩) = j
                      have : (⟨treeFirstChild p.2.1 hTt u_next, hmem_next⟩ : {i // i ∈ childFinset p}) =
                          sortedChild s.1 (s.2 j) := Subtype.ext (hu_fc.trans hch_eq)
                      rw [this, OrderIso.symm_apply_apply, Equiv.symm_apply_apply]
                    let v_next : Fin ((mFn s j).val + 1) :=
                      (be' s j).symm ⟨u_next, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hu_part⟩⟩
                    have hv_eq : (be' s j v_next).1 = u_next :=
                      congrArg Subtype.val ((be' s j).apply_symm_apply _)
                    have hadj_wp : p.2.1.Adj (wp.getVert t') (wp.getVert (t' + 1)) :=
                      wp.adj_getVert_succ (by omega)
                    have hadj_Tj : Tj.Adj v' v_next := by
                      change p.2.1.Adj (be' s j v').1.succ (be' s j v_next).1.succ
                      rw [hv'_eq, hv_eq, ← hu_eq]
                      exact hadj_wp
                    exact ⟨v_next, by rw [hv_eq, ← hu_eq], hv'_reach.trans hadj_Tj.reachable⟩
              obtain ⟨v_end, hv_end_eq, hv_end_reach⟩ := hstep_walk wp.length hlen_pos le_rfl
              have hv_eq_u : v_end = u := by
                apply (be' s j).injective
                apply Subtype.ext
                apply Fin.succ_injective
                rw [hv_end_eq, SimpleGraph.Walk.getVert_length]
              rwa [hv_eq_u] at hv_end_reach
            intro u v
            exact (hreach0 u).symm.trans (hreach0 v)
          have hTj_acyc : Tj.IsAcyclic := by
            let emb : Tj →g p.2.1 :=
              { toFun := fun u => (be' s j u).1.succ
                map_rel' := fun h => h }
            have hinj : Function.Injective emb := fun u v heq =>
              (be' s j).injective (Subtype.ext (Fin.succ_injective _ heq))
            intro v c hc
            exact hTt.isAcyclic (c.map emb) (hc.map hinj)
          have hTj_mem : Tj ∈ spanningTrees (incompatGraph P y.1 g) := by
            simp only [spanningTrees, Finset.mem_filter, Finset.mem_univ, true_and]
            exact ⟨hTj_le, ⟨hTj_conn, hTj_acyc⟩⟩
          ⟨y, g, ⟨Tj, hTj_mem⟩⟩
        let φ : Src → AllD := fun s =>
          ⟨⟨mFn s, hm_mem s⟩,
           ⟨⟨partFn s, Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun j => by
              change (fib s j).card = (mFn s j).val + 1
              exact (Nat.sub_add_cancel (hfib_pos s j)).symm⟩⟩,
            ⟨⟨ch s, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hch_mem s⟩⟩,
             compOf s⟩⟩⟩
        refine ⟨φ, ?_, ?_⟩
        · -- Injectivity of `φ`: recover `p.1`, `p.2.1`, and `s.2` from `φ s`.
          intro s₁ s₂ heq
          have hm_eq : ∀ j : Fin K, (mFn s₁ j).val = (mFn s₂ j).val := fun j =>
            congrArg Fin.val (congrFun (congrArg (fun d : AllD => d.1.1) heq) j)
          have hpart_eq : partFn s₁ = partFn s₂ :=
            congrArg (fun d : AllD => d.2.1.1) heq
          have hch_eq : ch s₁ = ch s₂ :=
            congrArg (fun d : AllD => d.2.2.1.1) heq
          have hfib_eq : ∀ j : Fin K, fib s₁ j = fib s₂ j := fun j => by
            ext i; simp [fib, hpart_eq]
          have hcomp_y : ∀ j : Fin K, (compOf s₁ j).1.1 = (compOf s₂ j).1.1 := fun j =>
            congrArg (fun d : AllD => (d.2.2.2 j).1.1) heq
          have hcomp_heq : ∀ j : Fin K, HEq (compOf s₁ j) (compOf s₂ j) := fun j => by
            have hfn : ∀ (m₁ m₂ : {m : Fin K → Fin n // m ∈ MSet})
                (d₁ : Decomp m₁.1) (d₂ : Decomp m₂.1),
                (⟨m₁, d₁⟩ : AllD) = ⟨m₂, d₂⟩ → HEq (d₁.2.2 j) (d₂.2.2 j) := by
              rintro m₁ _ d₁ d₂ h
              cases h; rfl
            exact hfn ⟨mFn s₁, hm_mem s₁⟩ ⟨mFn s₂, hm_mem s₂⟩ _ _ heq
          -- Helper: `blockEquiv` depends only on `(B, r)`.
          have hbe_val : ∀ (j : Fin K) (u : Fin ((mFn s₁ j).val + 1)),
              (be' s₁ j u).1 = (be' s₂ j (finCongr (by rw [hm_eq j]) u)).1 := by
            intro j u
            have hgen : ∀ (B₁ B₂ : Finset (Fin n)) (r₁ r₂ : Fin n)
                (h₁ : r₁ ∈ B₁) (h₂ : r₂ ∈ B₂)
                (a₁ a₂ : ℕ) (ha₁ : a₁ + 1 = B₁.card) (ha₂ : a₂ + 1 = B₂.card)
                (hB : B₁ = B₂) (hr : r₁ = r₂) (ha : a₁ = a₂) (k : Fin (a₁ + 1)),
                (blockEquiv B₁ r₁ h₁ (finCongr ha₁ k)).1 =
                (blockEquiv B₂ r₂ h₂ (finCongr ha₂ (finCongr (by rw [ha]) k))).1 := by
              rintro _ _ _ _ _ _ _ _ _ _ rfl rfl rfl _; rfl
            exact hgen (fib s₁ j) (fib s₂ j) (ch s₁ j) (ch s₂ j) _ _
              (mFn s₁ j).val (mFn s₂ j).val
              (Nat.sub_add_cancel (hfib_pos s₁ j)) (Nat.sub_add_cancel (hfib_pos s₂ j))
              (hfib_eq j) (congrFun hch_eq j) (hm_eq j) u
          -- Helper: equal `Comp` payloads give equal `g` values.
          have hg_eq : ∀ {r₁ r₂ : ℕ} (hr : r₁ = r₂) (c₁ : Comp r₁) (c₂ : Comp r₂),
              HEq c₁ c₂ → ∀ (q : Fin r₁), c₁.2.1 q = c₂.2.1 (finCongr hr q) := by
            rintro _ _ rfl c₁ c₂ hc q
            have : c₁ = c₂ := eq_of_heq hc
            rw [this]; rfl
          -- Helper: equal `Comp` payloads give identical adjacency.
          have hadj_iff : ∀ {r₁ r₂ : ℕ} (hr : r₁ = r₂) (c₁ : Comp r₁) (c₂ : Comp r₂),
              HEq c₁ c₂ → ∀ (u v : Fin (r₁ + 1)),
                c₁.2.2.1.Adj u v ↔
                  c₂.2.2.1.Adj (finCongr (by rw [hr]) u) (finCongr (by rw [hr]) v) := by
            rintro _ _ rfl c₁ c₂ hc u v
            have : c₁ = c₂ := eq_of_heq hc
            rw [this]; rfl
          -- Recover `f`: `s₁.1.1.1 i = s₂.1.1.1 i`.
          have hf_eq : s₁.1.1.1 = s₂.1.1.1 := by
            funext i
            let j := partFn s₁ i
            have hi1 : i ∈ fib s₁ j := Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩
            by_cases hci : i = ch s₁ j
            · have hy := hcomp_y j
              change s₁.1.1.1 (ch s₁ j) = s₂.1.1.1 (ch s₂ j) at hy
              rw [hci, hy, ← congrFun hch_eq j]
            · let u1 := (be' s₁ j).symm ⟨i, hi1⟩
              have hu1_val : (be' s₁ j u1).1 = i :=
                congrArg Subtype.val ((be' s₁ j).apply_symm_apply _)
              have hu1_ne : u1 ≠ 0 := by
                intro h0
                apply hci
                rw [← hu1_val, h0]
                change (be s₁ j ⟨0, hfib_pos s₁ j⟩).1 = ch s₁ j
                simp [be, blockEquiv]
              obtain ⟨q, hq⟩ := Fin.eq_succ_of_ne_zero hu1_ne
              have hq_val : (be' s₁ j q.succ).1 = i := by rw [← hq]; exact hu1_val
              have hq_val2 : (be' s₂ j (finCongr (hm_eq j) q).succ).1 = i := by
                rw [← hq_val, hbe_val j q.succ]
                rfl
              have hge := hg_eq (hm_eq j) (compOf s₁ j) (compOf s₂ j) (hcomp_heq j) q
              change s₁.1.1.1 (be' s₁ j q.succ).1 =
                s₂.1.1.1 (be' s₂ j (finCongr (hm_eq j) q).succ).1 at hge
              rwa [hq_val, hq_val2] at hge
          -- Helper: edges from `0` in `s.1.1.2.1` are precisely `ch s`.
          have hadj0_iff : ∀ (s : Src) (i : Fin n),
              s.1.1.2.1.Adj 0 i.succ ↔ ∃ j : Fin K, i = ch s j := by
            intro s i
            constructor
            · intro h
              have hm : i ∈ childFinset s.1.1 := Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩
              refine ⟨s.2.symm ((sortedChild s.1).symm ⟨i, hm⟩), ?_⟩
              simp [ch]
            · rintro ⟨j, rfl⟩
              exact (Finset.mem_filter.mp (sortedChild s.1 (s.2 j)).2).2
          -- Recover `T`: edges from `0` are `ch`, edges between nonzero vertices are `compOf.2.2`.
          have hT_eq : s₁.1.1.2.1 = s₂.1.1.2.1 := by
            ext u v
            refine Fin.cases ?_ ?_ u <;> refine Fin.cases ?_ ?_ v
            · simp
            · intro i; rw [hadj0_iff s₁ i, hadj0_iff s₂ i, hch_eq]
            · intro i
              rw [SimpleGraph.adj_comm, SimpleGraph.adj_comm (G := s₂.1.1.2.1),
                  hadj0_iff s₁ i, hadj0_iff s₂ i, hch_eq]
            · intro i₁ i₂
              have hTt1 : s₁.1.1.2.1.IsTree :=
                (by simpa [spanningTrees] using s₁.1.1.2.2 : _ ∧ s₁.1.1.2.1.IsTree).2
              have hTt2 : s₂.1.1.2.1.IsTree :=
                (by simpa [spanningTrees] using s₂.1.1.2.2 : _ ∧ s₂.1.1.2.1.IsTree).2
              constructor
              · intro hadj
                have hp_same : partFn s₁ i₁ = partFn s₁ i₂ := by
                  have hfc := treeFirstChild_eq_of_adj s₁.1.1.2.1 hTt1 hadj
                  have hmem1 : treeFirstChild s₁.1.1.2.1 hTt1 i₁ ∈ childFinset s₁.1.1 :=
                    Finset.mem_filter.mpr ⟨Finset.mem_univ _, (treeFirstChild_spec s₁.1.1.2.1 hTt1 i₁).2⟩
                  have hmem2 : treeFirstChild s₁.1.1.2.1 hTt1 i₂ ∈ childFinset s₁.1.1 :=
                    Finset.mem_filter.mpr ⟨Finset.mem_univ _, (treeFirstChild_spec s₁.1.1.2.1 hTt1 i₂).2⟩
                  have hsub : (⟨treeFirstChild s₁.1.1.2.1 hTt1 i₁, hmem1⟩ : {i // i ∈ childFinset s₁.1.1}) =
                      ⟨treeFirstChild s₁.1.1.2.1 hTt1 i₂, hmem2⟩ := Subtype.ext hfc.symm
                  exact congrArg (fun z => s₁.2.symm ((sortedChild s₁.1).symm z)) hsub
                let j := partFn s₁ i₁
                have hi1 : i₁ ∈ fib s₁ j := Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩
                have hi2 : i₂ ∈ fib s₁ j := Finset.mem_filter.mpr ⟨Finset.mem_univ _, hp_same.symm⟩
                let u1 := (be' s₁ j).symm ⟨i₁, hi1⟩
                let u2 := (be' s₁ j).symm ⟨i₂, hi2⟩
                have hu1 : (be' s₁ j u1).1 = i₁ := congrArg Subtype.val ((be' s₁ j).apply_symm_apply _)
                have hu2 : (be' s₁ j u2).1 = i₂ := congrArg Subtype.val ((be' s₁ j).apply_symm_apply _)
                have hadj1 : (compOf s₁ j).2.2.1.Adj u1 u2 := by
                  change s₁.1.1.2.1.Adj (be' s₁ j u1).1.succ (be' s₁ j u2).1.succ
                  rw [hu1, hu2]; exact hadj.symm
                have hadj2 := (hadj_iff (hm_eq j) (compOf s₁ j) (compOf s₂ j) (hcomp_heq j) u1 u2).mp hadj1
                change s₂.1.1.2.1.Adj
                  (be' s₂ j (finCongr (by rw [hm_eq j]) u1)).1.succ
                  (be' s₂ j (finCongr (by rw [hm_eq j]) u2)).1.succ at hadj2
                rw [← hbe_val j u1, ← hbe_val j u2, hu1, hu2] at hadj2
                exact hadj2.symm
              · intro hadj
                have hp_same : partFn s₂ i₁ = partFn s₂ i₂ := by
                  have hfc := treeFirstChild_eq_of_adj s₂.1.1.2.1 hTt2 hadj
                  have hmem1 : treeFirstChild s₂.1.1.2.1 hTt2 i₁ ∈ childFinset s₂.1.1 :=
                    Finset.mem_filter.mpr ⟨Finset.mem_univ _, (treeFirstChild_spec s₂.1.1.2.1 hTt2 i₁).2⟩
                  have hmem2 : treeFirstChild s₂.1.1.2.1 hTt2 i₂ ∈ childFinset s₂.1.1 :=
                    Finset.mem_filter.mpr ⟨Finset.mem_univ _, (treeFirstChild_spec s₂.1.1.2.1 hTt2 i₂).2⟩
                  have hsub : (⟨treeFirstChild s₂.1.1.2.1 hTt2 i₁, hmem1⟩ : {i // i ∈ childFinset s₂.1.1}) =
                      ⟨treeFirstChild s₂.1.1.2.1 hTt2 i₂, hmem2⟩ := Subtype.ext hfc.symm
                  exact congrArg (fun z => s₂.2.symm ((sortedChild s₂.1).symm z)) hsub
                let j := partFn s₂ i₁
                have hi1 : i₁ ∈ fib s₁ j := by
                  rw [hfib_eq j]; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩
                have hi2 : i₂ ∈ fib s₁ j := by
                  rw [hfib_eq j]; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hp_same.symm⟩
                let u1 := (be' s₁ j).symm ⟨i₁, hi1⟩
                let u2 := (be' s₁ j).symm ⟨i₂, hi2⟩
                have hu1 : (be' s₁ j u1).1 = i₁ := congrArg Subtype.val ((be' s₁ j).apply_symm_apply _)
                have hu2 : (be' s₁ j u2).1 = i₂ := congrArg Subtype.val ((be' s₁ j).apply_symm_apply _)
                have hadj2 : (compOf s₂ j).2.2.1.Adj
                    (finCongr (by rw [hm_eq j]) u1) (finCongr (by rw [hm_eq j]) u2) := by
                  change s₂.1.1.2.1.Adj
                    (be' s₂ j (finCongr (by rw [hm_eq j]) u1)).1.succ
                    (be' s₂ j (finCongr (by rw [hm_eq j]) u2)).1.succ
                  rw [← hbe_val j u1, ← hbe_val j u2, hu1, hu2]
                  exact hadj.symm
                have hadj1 := (hadj_iff (hm_eq j) (compOf s₁ j) (compOf s₂ j) (hcomp_heq j) u1 u2).mpr hadj2
                change s₁.1.1.2.1.Adj (be' s₁ j u1).1.succ (be' s₁ j u2).1.succ at hadj1
                rw [hu1, hu2] at hadj1
                exact hadj1.symm
          have hp_eq : s₁.1 = s₂.1 := by
            apply Subtype.ext
            cases h1 : s₁.1.1 with
            | mk f1 T1 =>
              cases h2 : s₂.1.1 with
              | mk f2 T2 =>
                have hf' : f1 = f2 := by rw [h1, h2] at hf_eq; exact hf_eq
                have hT' : T1.1 = T2.1 := by rw [h1, h2] at hT_eq; exact hT_eq
                subst hf'
                have : T1 = T2 := Subtype.ext hT'
                rw [this]
          have hσ_eq : s₁.2 = s₂.2 := by
            ext j
            have h := congrFun hch_eq j
            change (sortedChild s₁.1 (s₁.2 j)).1 = (sortedChild s₂.1 (s₂.2 j)).1 at h
            rw [hp_eq] at h
            have h2 : sortedChild s₂.1 (s₁.2 j) = sortedChild s₂.1 (s₂.2 j) := Subtype.ext h
            exact congrArg Fin.val ((sortedChild s₂.1).injective h2)
          exact Prod.ext hp_eq hσ_eq
        · -- Weight preservation: `dwt (φ s).2 = ∏ i : Fin n, wt (s.1.1.1 i)`.
          intro s
          change ∏ j : Fin K, (wt (s.1.1.1 (ch s j)) *
            ∏ r : Fin (mFn s j).val, wt (s.1.1.1 (be' s j r.succ).1)) =
            ∏ i : Fin n, wt (s.1.1.1 i)
          have h1 : ∀ j : Fin K,
              wt (s.1.1.1 (ch s j)) *
                ∏ r : Fin (mFn s j).val, wt (s.1.1.1 (be' s j r.succ).1) =
              ∏ u : Fin ((mFn s j).val + 1), wt (s.1.1.1 (be' s j u).1) := by
            intro j
            rw [Fin.prod_univ_succ]
            have : (be' s j 0).1 = ch s j := by
              change (be s j ⟨0, hfib_pos s j⟩).1 = ch s j; simp [be, blockEquiv]
            rw [this]
          simp_rw [h1]
          have h2 : ∀ j : Fin K,
              ∏ u : Fin ((mFn s j).val + 1), wt (s.1.1.1 (be' s j u).1) =
              ∏ i ∈ fib s j, wt (s.1.1.1 i) := by
            intro j
            rw [← Finset.prod_coe_sort (fib s j)]
            exact Fintype.prod_equiv (be' s j)
              (fun u => wt (s.1.1.1 (be' s j u).1))
              (fun i => wt (s.1.1.1 i.1))
              (fun _ => rfl)
          simp_rw [h2]
          rw [← Finset.prod_biUnion]
          · refine Finset.prod_congr ?_ fun _ _ => rfl
            ext i; simp [fib]
          · intro j₁ _ j₂ _ hne
            change Disjoint _ _
            rw [Finset.disjoint_left]
            intro i h1 h2
            exact hne ((Finset.mem_filter.mp h1).2.symm.trans (Finset.mem_filter.mp h2).2)
      obtain ⟨φ, hφ_inj, hφ_wt⟩ := hsrc_to_allD
      calc (K.factorial : ℝ) * ∑ p ∈ FTK, ∏ i : Fin n, wt (p.1 i)
          = ∑ s : Src, ∏ i : Fin n, wt (s.1.1.1 i) := by
            rw [Fintype.sum_prod_type]
            simp only [Finset.sum_const, Finset.card_univ, Fintype.card_perm, Fintype.card_fin,
              nsmul_eq_mul, ← Finset.mul_sum]
            rw [← Finset.sum_coe_sort FTK]
        _ = ∑ s : Src, dwt (φ s).2 := Finset.sum_congr rfl fun s _ => (hφ_wt s).symm
        _ ≤ ∑ D : AllD, dwt D.2 := by
            rw [← Finset.sum_image (s := Finset.univ) (f := fun D : AllD => dwt D.2)
              (g := φ) (fun a _ b _ h => hφ_inj h)]
            exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) fun D _ _ =>
              Finset.prod_nonneg fun j _ =>
                mul_nonneg (hwt_nonneg _) (Finset.prod_nonneg fun _ _ => hwt_nonneg _)
        _ = ∑ m ∈ MSet, ∑ D : Decomp m, dwt D := by
            rw [Fintype.sum_sigma]
            exact Finset.sum_coe_sort MSet (fun m => ∑ D : Decomp m, dwt D)
        _ ≤ ∑ m ∈ MSet, (n.factorial : ℝ) * sizeTerm K (fun j => (m j).val + 1) :=
            Finset.sum_le_sum fun m hm => hdecomp_le m hm
        _ = (n.factorial : ℝ) * ∑ m ∈ MSet, sizeTerm K (fun j => (m j).val + 1) := by
            rw [Finset.mul_sum]
    have hnf_pos : (0 : ℝ) < n.factorial := Nat.cast_pos.mpr (Nat.factorial_pos n)
    have hkf_pos : (0 : ℝ) < K.factorial := Nat.cast_pos.mpr (Nat.factorial_pos K)
    have hdiv : ((n.factorial : ℝ)⁻¹) * ∑ p ∈ FTK, ∏ i : Fin n, wt (p.1 i) ≤
        ((K.factorial : ℝ)⁻¹) * ∑ m ∈ MSet, sizeTerm K (fun j => (m j).val + 1) := by
      have h1 := mul_le_mul_of_nonneg_left hmain_k (inv_nonneg.mpr (mul_pos hnf_pos hkf_pos).le)
      field_simp [hnf_pos.ne', hkf_pos.ne'] at h1 ⊢
      linarith
    exact hdiv
  -- Step 2: Sum over `n = 1, ..., N + 1` and relax `∑ (m j + 1) = n` to `∀ j, m j ≤ N`.
  have hpoly : treeSum P d (N + 1) x ≤
      ∑ k ∈ Finset.range (N + 2), S ^ k / (k.factorial : ℝ) := by
    have hsplit : treeSum P d (N + 1) x =
        1 + ∑ n ∈ Finset.range (N + 1), treeTerm P d (n + 1) x := by
      unfold treeSum
      rw [Finset.sum_range_succ', treeTerm_zero, add_comm]
    have hsplitS : ∑ k ∈ Finset.range (N + 2), S ^ k / (k.factorial : ℝ) =
        1 + ∑ k ∈ Finset.range (N + 1), S ^ (k + 1) / ((k + 1).factorial : ℝ) := by
      rw [Finset.sum_range_succ']
      simp [add_comm]
    rw [hsplit, hsplitS]
    refine add_le_add_right ?_ 1
    calc ∑ n ∈ Finset.range (N + 1), treeTerm P d (n + 1) x
        ≤ ∑ n ∈ Finset.range (N + 1),
            ∑ k ∈ Finset.range (n + 1),
              (((k + 1).factorial : ℝ)⁻¹) *
                ∑ m ∈ (Finset.univ : Finset (Fin (k + 1) → Fin (n + 1))).filter
                  (fun m => ∑ j, ((m j).val + 1) = n + 1),
                  sizeTerm (k + 1) (fun j => (m j).val + 1) :=
          Finset.sum_le_sum fun n _ => hterm_le (n + 1) (Nat.succ_pos n)
      _ ≤ ∑ n ∈ Finset.range (N + 1),
            ∑ k ∈ Finset.range (N + 1),
              (((k + 1).factorial : ℝ)⁻¹) *
                ∑ m ∈ (Finset.univ : Finset (Fin (k + 1) → Fin (N + 1))).filter
                  (fun m => ∑ j, ((m j).val + 1) = n + 1),
                  sizeTerm (k + 1) (fun j => (m j).val + 1) := by
          refine Finset.sum_le_sum fun n hn => ?_
          have hn_le : n ≤ N := Nat.lt_succ_iff.mp (Finset.mem_range.mp hn)
          refine (Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono (by omega : n + 1 ≤ N + 1))
            (fun k _ _ => mul_nonneg (inv_nonneg.mpr (Nat.cast_nonneg _))
              (Finset.sum_nonneg fun m _ => Finset.prod_nonneg fun j _ =>
                Finset.sum_nonneg fun y _ => mul_nonneg (hwt_nonneg y) (treeTerm_nonneg P d _ y)))).trans' ?_
          refine Finset.sum_le_sum fun k _ => ?_
          refine mul_le_mul_of_nonneg_left ?_ (inv_nonneg.mpr (Nat.cast_nonneg _))
          let lift : (Fin (k + 1) → Fin (n + 1)) → (Fin (k + 1) → Fin (N + 1)) :=
            fun m j => ⟨(m j).val, by omega⟩
          have hlift_inj : Function.Injective lift := fun m₁ m₂ heq =>
            funext fun j => Fin.ext (by simpa [lift] using congrArg Fin.val (congrFun heq j))
          have hlift_mem : ∀ m ∈ (Finset.univ : Finset (Fin (k + 1) → Fin (n + 1))).filter
              (fun m => ∑ j, ((m j).val + 1) = n + 1),
              lift m ∈ (Finset.univ : Finset (Fin (k + 1) → Fin (N + 1))).filter
                (fun m => ∑ j, ((m j).val + 1) = n + 1) := by
            intro m hm
            exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, (Finset.mem_filter.mp hm).2⟩
          have hsum_img :
              ∑ m ∈ (Finset.univ : Finset (Fin (k + 1) → Fin (n + 1))).filter
                (fun m => ∑ j, ((m j).val + 1) = n + 1),
                sizeTerm (k + 1) (fun j => (m j).val + 1) =
              ∑ m ∈ ((Finset.univ : Finset (Fin (k + 1) → Fin (n + 1))).filter
                (fun m => ∑ j, ((m j).val + 1) = n + 1)).image lift,
                sizeTerm (k + 1) (fun j => (m j).val + 1) := by
            rw [Finset.sum_image (fun a _ b _ h => hlift_inj h)]
          rw [hsum_img]
          refine Finset.sum_le_sum_of_subset_of_nonneg ?_ (fun m _ _ =>
            Finset.prod_nonneg fun j _ => Finset.sum_nonneg fun y _ =>
              mul_nonneg (hwt_nonneg y) (treeTerm_nonneg P d _ y))
          intro m hm
          obtain ⟨m₀, hm₀, rfl⟩ := Finset.mem_image.mp hm
          exact hlift_mem m₀ hm₀
      _ = ∑ k ∈ Finset.range (N + 1),
            (((k + 1).factorial : ℝ)⁻¹) *
              ∑ n ∈ Finset.range (N + 1),
                ∑ m ∈ (Finset.univ : Finset (Fin (k + 1) → Fin (N + 1))).filter
                  (fun m => ∑ j, ((m j).val + 1) = n + 1),
                  sizeTerm (k + 1) (fun j => (m j).val + 1) := by
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [Finset.mul_sum]
      _ ≤ ∑ k ∈ Finset.range (N + 1),
            (((k + 1).factorial : ℝ)⁻¹) *
              ∑ m : Fin (k + 1) → Fin (N + 1),
                sizeTerm (k + 1) (fun j => (m j).val + 1) := by
          refine Finset.sum_le_sum fun k _ => ?_
          refine mul_le_mul_of_nonneg_left ?_ (inv_nonneg.mpr (Nat.cast_nonneg _))
          rw [← Finset.sum_biUnion]
          · exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) fun m _ _ =>
              Finset.prod_nonneg fun j _ => Finset.sum_nonneg fun y _ =>
                mul_nonneg (hwt_nonneg y) (treeTerm_nonneg P d _ y)
          · intro n₁ _ n₂ _ hne
            change Disjoint _ _
            rw [Finset.disjoint_left]
            intro m h1 h2
            have e1 := (Finset.mem_filter.mp h1).2
            have e2 := (Finset.mem_filter.mp h2).2
            omega
      _ = ∑ k ∈ Finset.range (N + 1), S ^ (k + 1) / ((k + 1).factorial : ℝ) := by
          refine Finset.sum_congr rfl fun k _ => ?_
          have hprod_S : ∑ m : Fin (k + 1) → Fin (N + 1),
              sizeTerm (k + 1) (fun j => (m j).val + 1) = S ^ (k + 1) := by
            have h1 : ∀ j : Fin (k + 1),
                ∑ r : Fin (N + 1), ∑ y ∈ nbrs, wt y * treeTerm P d r.val y = S := by
              intro _
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun y _ => ?_
              rw [← Finset.mul_sum]
              congr 1
              exact Fin.sum_univ_eq_sum_range (fun r => treeTerm P d r y) (N + 1)
            unfold sizeTerm
            simp only [Nat.add_sub_cancel]
            rw [← Fintype.prod_sum (fun (_ : Fin (k + 1)) (r : Fin (N + 1)) =>
              ∑ y ∈ nbrs, wt y * treeTerm P d r.val y)]
            simp only [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
            rw [h1 0]
          rw [hprod_S, div_eq_inv_mul]
  exact hpoly.trans (Real.sum_le_exp_of_nonneg hS_nonneg (N + 2))

/-- **Kotecký–Preiss bound on the truncated tree sum (induction on `N`).** -/
theorem treeSum_le_exp_a (P : PolymerSystem γ) (d : γ → ℝ) (hKP : KPCriterion P d)
    (N : ℕ) (x : γ) :
    treeSum P d N x ≤ Real.exp (P.a x) := by
  induction N generalizing x with
  | zero =>
    unfold treeSum
    rw [Finset.range_one, Finset.sum_singleton, treeTerm_zero]
    exact Real.one_le_exp (P.a_nonneg x)
  | succ N ih =>
    calc treeSum P d (N + 1) x
        ≤ Real.exp (∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
            |P.w y| * Real.exp (d y) * treeSum P d N y) :=
          treeSum_succ_le_exp P d N x
      _ ≤ Real.exp (∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
            |P.w y| * Real.exp (d y) * Real.exp (P.a y)) := by
          apply Real.exp_le_exp.mpr
          refine Finset.sum_le_sum fun y _ => ?_
          exact mul_le_mul_of_nonneg_left (ih y)
            (mul_nonneg (abs_nonneg _) (Real.exp_pos _).le)
      _ = Real.exp (∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
            |P.w y| * Real.exp (P.a y + d y)) := by
          congr 1
          refine Finset.sum_congr rfl fun y _ => ?_
          rw [mul_assoc, ← Real.exp_add, add_comm (d y) (P.a y)]
      _ ≤ Real.exp (P.a x) := Real.exp_le_exp.mpr (hKP x)

/-- **Summability of the pinned Ursell cluster series under the Kotecký–Preiss criterion.** -/
theorem kp_summable_clusterTerm (P : PolymerSystem γ) (d : γ → ℝ) (hKP : KPCriterion P d)
    (x : γ) :
    Summable (fun n => clusterTerm P d n x) := by
  refine summable_of_sum_range_le (c := Real.exp (P.a x))
    (fun n => clusterTerm_nonneg P d n x) (fun N => ?_)
  cases N with
  | zero => simp [(Real.exp_pos _).le]
  | succ N =>
    calc ∑ n ∈ Finset.range (N + 1), clusterTerm P d n x
        ≤ ∑ n ∈ Finset.range (N + 1), treeTerm P d n x :=
          Finset.sum_le_sum fun n _ => clusterTerm_le_treeTerm P d n x
      _ = treeSum P d N x := rfl
      _ ≤ Real.exp (P.a x) := treeSum_le_exp_a P d hKP N x

/-- **Pinned Ursell bound:** `∑' n, clusterTerm P d n x ≤ exp (a x)`. -/
theorem kp_ursell_tsum_le_exp_a (P : PolymerSystem γ) (d : γ → ℝ) (hKP : KPCriterion P d)
    (x : γ) :
    ∑' n, clusterTerm P d n x ≤ Real.exp (P.a x) := by
  refine Real.tsum_le_of_sum_range_le (fun n => clusterTerm_nonneg P d n x) (fun N => ?_)
  cases N with
  | zero => simp [(Real.exp_pos _).le]
  | succ N =>
    calc ∑ n ∈ Finset.range (N + 1), clusterTerm P d n x
        ≤ ∑ n ∈ Finset.range (N + 1), treeTerm P d n x :=
          Finset.sum_le_sum fun n _ => clusterTerm_le_treeTerm P d n x
      _ = treeSum P d N x := rfl
      _ ≤ Real.exp (P.a x) := treeSum_le_exp_a P d hKP N x

/-- **Kotecký–Preiss Decay Bound (1986):**
    If an abstract polymer system `(γ, incompat, w, a)` satisfies the KP criterion
    with decay weight `d : γ → ℝ`,
    `∀ x, ∑ y with incompat x y, |w y| * exp (a y + d y) ≤ a x`,
    then for every polymer `x : γ`, the full infinite cluster sum pinned to `x`
    converges absolutely and satisfies
    `∑ y with incompat x y, |w y| * exp (d y) * (∑' n, clusterTerm P d n y) ≤ a x`. -/
theorem kotecky_preiss_decay_bound (P : PolymerSystem γ) (d : γ → ℝ) (hKP : KPCriterion P d)
    (x : γ) :
    ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
      |P.w y| * Real.exp (d y) * (∑' n, clusterTerm P d n y) ≤ P.a x := by
  calc ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
        |P.w y| * Real.exp (d y) * (∑' n, clusterTerm P d n y)
      ≤ ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
          |P.w y| * Real.exp (d y) * Real.exp (P.a y) := by
        refine Finset.sum_le_sum fun y _ => ?_
        exact mul_le_mul_of_nonneg_left (kp_ursell_tsum_le_exp_a P d hKP y)
          (mul_nonneg (abs_nonneg _) (Real.exp_pos _).le)
    _ = ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
          |P.w y| * Real.exp (P.a y + d y) := by
        refine Finset.sum_congr rfl fun y _ => ?_
        rw [mul_assoc, ← Real.exp_add, add_comm (d y) (P.a y)]
    _ ≤ P.a x := hKP x

/-- Specialization of `kotecky_preiss_decay_bound` with zero decay weight (`d = 0`). -/
theorem kotecky_preiss_bound (P : PolymerSystem γ) (hKP : KPCriterion P (fun _ => 0))
    (x : γ) :
    ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
      |P.w y| * (∑' n, clusterTerm P (fun _ => 0) n y) ≤ P.a x := by
  simpa using kotecky_preiss_decay_bound P (fun _ => 0) hKP x

end KPMain

end LatticeGauge.KoteckyPreiss
