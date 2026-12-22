/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib

/-!
# 4D Lattice Animal Counting Bound

This module proves the DFS stack-machine counting bound for lattice animals
(connected finite vertex subsets) containing a fixed root vertex `v₀` in any
locally finite graph of maximum degree `Δ`, with **no `[Fintype V]` assumption**
so it applies directly to infinite lattices (`ℤ⁴` and its 4D plaquette graph).

## Main Results
- `card_animals_le_four_mul_deg_pow`: in any graph with neighbor map
  `nbrs : V → Finset V` of max degree `Δ`, any finite set `A` of connected
  vertex subsets of size `n ≥ 1` containing `v₀` satisfies
  `A.card ≤ (4 * Δ) ^ (n - 1)`.
- `card_site4D_animals_le`: on the 4D hypercubic site lattice `ℤ⁴` (`Δ = 8`),
  `A.card ≤ 32 ^ (n - 1)`.
- `plaq4DNbrs_card_le`: every plaquette in 4D has at most `20` link-adjacent
  distinct plaquettes (`4` boundary links × `5` other plaquettes per link).
- `card_plaq4D_animals_le`: on the 4D plaquette-adjacency graph (`Δ = 20`),
  `A.card ≤ 80 ^ (n - 1)`.
- `kp_pinned_sum_le_of_plaq_bound`: explicit geometric-series bound on any finite
  sum over plaquette clusters containing `p₀` with weights `|w S| ≤ r ^ |S|`
  whenever `80 * r * exp a < 1`.
-/

set_option autoImplicit false

namespace LatticeGauge.LatticeAnimal

open Finset BigOperators

/-! ### 1. Abstract DFS stack-machine bound on any graph of max degree `Δ` -/

/-- A subset `S : Finset V` is connected under a neighbor map `nbrs : V → Finset V`
    if any two vertices in `S` are joined by a finite step-by-step path staying in `S`. -/
def IsConn {V : Type*} (nbrs : V → Finset V) (S : Finset V) : Prop :=
  ∀ u ∈ S, ∀ v ∈ S, Relation.ReflTransGen (fun a b => a ∈ S ∧ b ∈ S ∧ b ∈ nbrs a) u v

/-- A DFS instruction: `some k` pushes the `k`-th neighbor; `none` pops back to parent. -/
abbrev DFSInstr (Δ : ℕ) := Option (Fin Δ)

/-- Execute a list of DFS instructions starting from a stack of visited vertices,
    recording every visited vertex. -/
def dfsExec {V : Type*} [DecidableEq V] {Δ : ℕ}
    (step : V → Fin Δ → Option V) :
    List (DFSInstr Δ) → List V → Finset V → Finset V
  | [], _, visited => visited
  | none :: rest, _ :: stack, visited => dfsExec step rest stack visited
  | none :: rest, [], visited => dfsExec step rest [] visited
  | some k :: rest, curr :: stack, visited =>
      match step curr k with
      | some nxt => dfsExec step rest (nxt :: curr :: stack) (insert nxt visited)
      | none => dfsExec step rest (curr :: stack) visited
  | some _ :: rest, [], visited => dfsExec step rest [] visited

/-- Number of `some _` (`push`) instructions in a DFS code. -/
def pushCount {Δ : ℕ} : List (DFSInstr Δ) → ℕ
  | [] => 0
  | some _ :: rest => pushCount rest + 1
  | none :: rest => pushCount rest

private lemma pushCount_append {Δ : ℕ} (a b : List (DFSInstr Δ)) :
    pushCount (a ++ b) = pushCount a + pushCount b := by
  induction a with
  | nil => simp [pushCount]
  | cons hd tl ih =>
    cases hd with
    | none => simp [pushCount, ih]
    | some _ => simp [pushCount, ih]; omega

/-- General DFS tree-exploration lemma: starting at `curr ∈ S` with `visited ⊆ S`,
    we can append a code that explores all unvisited vertices reachable from `curr`
    and returns to the exact same stack `curr :: stack`, using `2 * |V_new|`
    instructions with exactly `|V_new|` pushes. -/
private lemma dfs_explore_from {V : Type*} [DecidableEq V] {Δ : ℕ}
    (nbrs : V → Finset V)
    (step : V → Fin Δ → Option V)
    (hcov : ∀ u v, v ∈ nbrs u → ∃ k : Fin Δ, step u k = some v)
    (S : Finset V) :
    ∀ (m : ℕ) (curr : V) (stack : List V) (visited : Finset V),
      curr ∈ S →
      visited ⊆ S →
      (S \ visited).card ≤ m →
      ∃ (code : List (DFSInstr Δ)) (visited' : Finset V),
        visited ⊆ visited' ∧
        visited' ⊆ S ∧
        code.length = 2 * (visited' \ visited).card ∧
        pushCount code = (visited' \ visited).card ∧
        (∀ tail,
          dfsExec step (code ++ tail) (curr :: stack) visited =
          dfsExec step tail (curr :: stack) visited') ∧
        (∀ v ∈ S, v ∉ visited' →
          v ∉ nbrs curr ∧ ∀ u ∈ visited' \ visited, v ∉ nbrs u) := by
  intro m
  induction m with
  | zero =>
    intro curr stack visited hcurr hsub hcard
    have hempty : S \ visited = ∅ := Finset.card_eq_zero.mp (Nat.le_zero.mp hcard)
    have hEq : visited = S := le_antisymm hsub (Finset.sdiff_eq_empty_iff_subset.mp hempty)
    refine ⟨[], visited, le_rfl, hsub, by simp, by simp [pushCount], fun _ => rfl, ?_⟩
    intro v hv hvn; exact absurd (hEq ▸ hv) hvn
  | succ m ih =>
    intro curr stack visited hcurr hsub hcard
    by_cases hnbr : ∃ w ∈ S, w ∉ visited ∧ w ∈ nbrs curr
    · obtain ⟨w, hwS, hw_unvis, hw_adj⟩ := hnbr
      obtain ⟨k, hk⟩ := hcov curr w hw_adj
      let vis1 := insert w visited
      have hsub1 : vis1 ⊆ S := Finset.insert_subset hwS hsub
      have hcard1 : (S \ vis1).card ≤ m := by
        have hss : S \ vis1 = (S \ visited).erase w := by
          ext x; simp [vis1, and_left_comm]
        rw [hss, Finset.card_erase_of_mem (Finset.mem_sdiff.mpr ⟨hwS, hw_unvis⟩)]
        omega
      obtain ⟨c1, vis2, h12, h2S, hc1_len, hc1_push, hc1_exec, hc1_sat⟩ :=
        ih w (curr :: stack) vis1 hwS hsub1 hcard1
      have hcard2 : (S \ vis2).card ≤ m := by
        have hle : (S \ vis2).card ≤ (S \ vis1).card :=
          Finset.card_le_card (Finset.sdiff_subset_sdiff le_rfl h12)
        omega
      obtain ⟨c2, vis3, h23, h3S, hc2_len, hc2_push, hc2_exec, hc2_sat⟩ :=
        ih curr stack vis2 hcurr h2S hcard2
      have hsplit_card : (vis3 \ visited).card = (vis3 \ vis2).card + (vis2 \ vis1).card + 1 := by
        have h1 : (vis1 \ visited).card = 1 := by
          have : vis1 \ visited = {w} := by
            ext x; simp only [vis1, Finset.mem_sdiff, Finset.mem_insert, Finset.mem_singleton]
            constructor
            · rintro ⟨rfl | hx, hn⟩; exact rfl; exact absurd hx hn
            · rintro rfl; exact ⟨Or.inl rfl, hw_unvis⟩
          rw [this, Finset.card_singleton]
        have h2 : (vis3 \ visited).card = (vis3 \ vis1).card + (vis1 \ visited).card := by
          have hunion : vis3 \ visited = (vis3 \ vis1) ∪ (vis1 \ visited) := by
            ext x; simp only [Finset.mem_sdiff, Finset.mem_union]
            constructor
            · intro ⟨h3, hn⟩
              by_cases h1x : x ∈ vis1
              · exact Or.inr ⟨h1x, hn⟩
              · exact Or.inl ⟨h3, h1x⟩
            · rintro (⟨h3, hn1⟩ | ⟨h1x, hn⟩)
              · exact ⟨h3, fun hx => hn1 (Finset.subset_insert w visited hx)⟩
              · exact ⟨h23 (h12 h1x), hn⟩
          rw [hunion, Finset.card_union_of_disjoint]
          rw [Finset.disjoint_left]; intro x hx1 hx2
          exact (Finset.mem_sdiff.mp hx1).2 (Finset.mem_sdiff.mp hx2).1
        have h3 : (vis3 \ vis1).card = (vis3 \ vis2).card + (vis2 \ vis1).card := by
          have hunion : vis3 \ vis1 = (vis3 \ vis2) ∪ (vis2 \ vis1) := by
            ext x; simp only [Finset.mem_sdiff, Finset.mem_union]
            constructor
            · intro ⟨h3, hn⟩
              by_cases h2x : x ∈ vis2
              · exact Or.inr ⟨h2x, hn⟩
              · exact Or.inl ⟨h3, h2x⟩
            · rintro (⟨h3, hn2⟩ | ⟨h2x, hn⟩)
              · exact ⟨h3, fun hx => hn2 (h12 hx)⟩
              · exact ⟨h23 h2x, hn⟩
          rw [hunion, Finset.card_union_of_disjoint]
          rw [Finset.disjoint_left]; intro x hx1 hx2
          exact (Finset.mem_sdiff.mp hx1).2 (Finset.mem_sdiff.mp hx2).1
        omega
      refine ⟨some k :: (c1 ++ none :: c2), vis3,
        (Finset.subset_insert w visited).trans (h12.trans h23), h3S, ?_, ?_, ?_, ?_⟩
      · simp only [List.length_cons, List.length_append, hc1_len, hc2_len]; omega
      · simp only [pushCount, pushCount_append, hc1_push, hc2_push]; omega
      · intro tail
        simp only [List.cons_append, List.append_assoc, dfsExec, hk]
        rw [hc1_exec (none :: (c2 ++ tail))]
        simp only [dfsExec]
        exact hc2_exec tail
      · intro v hv hvn3
        have hvn2 : v ∉ vis2 := fun hx => hvn3 (h23 hx)
        have ⟨hnc, hno23⟩ := hc2_sat v hv hvn3
        have ⟨hnw, hno12⟩ := hc1_sat v hv hvn2
        refine ⟨hnc, fun u hu => ?_⟩
        by_cases hu2 : u ∈ vis2
        · by_cases huw : u = w
          · subst huw; exact hnw
          · have hu1 : u ∉ vis1 := by
              intro hmem
              have : u ∈ visited := by
                rcases Finset.mem_insert.mp hmem with rfl | hv'
                · exact absurd rfl huw
                · exact hv'
              exact (Finset.mem_sdiff.mp hu).2 this
            exact hno12 u (Finset.mem_sdiff.mpr ⟨hu2, hu1⟩)
        · exact hno23 u (Finset.mem_sdiff.mpr ⟨(Finset.mem_sdiff.mp hu).1, hu2⟩)
    · push Not at hnbr
      refine ⟨[], visited, le_rfl, hsub, by simp, by simp [pushCount], fun _ => rfl, ?_⟩
      intro v hv hvn
      exact ⟨hnbr v hv hvn, fun u hu => absurd (Finset.mem_sdiff.mp hu).2 (by simp [(Finset.mem_sdiff.mp hu).1])⟩

/-- Every connected finite vertex subset `S` containing `v₀` admits a DFS code of length
    `2 * (S.card - 1)` with exactly `S.card - 1` pushes that recovers `S` exactly. -/
private lemma exists_dfs_code {V : Type*} [DecidableEq V] {Δ : ℕ}
    (nbrs : V → Finset V)
    (step : V → Fin Δ → Option V)
    (hcov : ∀ u v, v ∈ nbrs u → ∃ k : Fin Δ, step u k = some v)
    (S : Finset V) (v₀ : V) (hv₀ : v₀ ∈ S) (hconn : IsConn nbrs S) :
    ∃ code : List (DFSInstr Δ),
      code.length = 2 * (S.card - 1) ∧
      pushCount code = S.card - 1 ∧
      dfsExec step code [v₀] {v₀} = S := by
  obtain ⟨code, vis, hsub0, hsubS, hlen, hpush, hexec, hsat⟩ :=
    dfs_explore_from nbrs step hcov S (S \ {v₀}).card v₀ [] {v₀}
      hv₀ (Finset.singleton_subset_iff.mpr hv₀) le_rfl
  have hvis_eq : vis = S := by
    apply le_antisymm hsubS
    intro v hv
    have hreach := hconn v₀ hv₀ v hv
    have : ∀ x, Relation.ReflTransGen (fun a b => a ∈ S ∧ b ∈ S ∧ b ∈ nbrs a) v₀ x → x ∈ vis := by
      intro x hx
      induction hx with
      | refl => exact hsub0 (Finset.mem_singleton_self v₀)
      | @tail a b _ hstep ih =>
        by_contra hb_not
        have ⟨hnb0, hno⟩ := hsat b hstep.2.1 hb_not
        by_cases ha0 : a = v₀
        · subst ha0; exact hnb0 hstep.2.2
        · exact hno a (Finset.mem_sdiff.mpr ⟨ih, by simp [ha0]⟩) hstep.2.2
    exact this v hreach
  rw [hvis_eq] at hlen hpush hexec
  have hcard : (S \ {v₀}).card = S.card - 1 := by
    rw [Finset.sdiff_singleton_eq_erase, Finset.card_erase_of_mem hv₀]
  refine ⟨code, by rw [hlen, hcard], by rw [hpush, hcard], ?_⟩
  have := hexec []
  simpa [dfsExec] using this

/-- **Counting DFS codes**: the number of lists `code : List (Option (Fin Δ))` of length `L`
    with `pushCount code = p` is at most `2 ^ L * Δ ^ p`. -/
private lemma card_dfs_codes_le (Δ : ℕ) :
    ∀ (L p : ℕ),
      ∃ (C : Finset (List (DFSInstr Δ))),
        (∀ code : List (DFSInstr Δ), code.length = L → pushCount code = p → code ∈ C) ∧
        C.card ≤ 2 ^ L * Δ ^ p := by
  intro L
  induction L with
  | zero =>
    intro p
    by_cases hp : p = 0
    · subst hp
      refine ⟨{[]}, fun code hlen _ => ?_, by simp⟩
      simp [List.eq_nil_of_length_eq_zero hlen]
    · refine ⟨∅, fun code hlen hpush => ?_, by simp⟩
      have := List.eq_nil_of_length_eq_zero hlen
      subst this; exact absurd hpush.symm hp
  | succ L ih =>
    intro p
    obtain ⟨C_pop, hpop_mem, hpop_card⟩ := ih p
    by_cases hp : p = 0
    · subst hp
      refine ⟨C_pop.image (List.cons none), ?_, ?_⟩
      · intro code hlen hpush
        cases code with
        | nil => simp at hlen
        | cons hd tl =>
          cases hd with
          | none =>
            exact Finset.mem_image.mpr
              ⟨tl, hpop_mem tl (by simpa using hlen) (by simpa [pushCount] using hpush), rfl⟩
          | some _ => simp [pushCount] at hpush
      · calc (C_pop.image (List.cons none)).card
            ≤ C_pop.card := Finset.card_image_le
          _ ≤ 2 ^ L * Δ ^ 0 := hpop_card
          _ ≤ 2 ^ (L + 1) * Δ ^ 0 := by rw [pow_succ]; nlinarith
    · obtain ⟨q, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hp
      obtain ⟨C_push, hpush_mem, hpush_card⟩ := ih q
      let C_all_push := (Finset.univ : Finset (Fin Δ)).biUnion
        (fun k => C_push.image (List.cons (some k)))
      refine ⟨C_pop.image (List.cons none) ∪ C_all_push, ?_, ?_⟩
      · intro code hlen hpush
        cases code with
        | nil => simp at hlen
        | cons hd tl =>
          cases hd with
          | none =>
            exact Finset.mem_union_left _
              (Finset.mem_image.mpr ⟨tl, hpop_mem tl (by simpa using hlen) (by simpa [pushCount] using hpush), rfl⟩)
          | some k =>
            refine Finset.mem_union_right _ (Finset.mem_biUnion.mpr ⟨k, Finset.mem_univ k, ?_⟩)
            exact Finset.mem_image.mpr ⟨tl, hpush_mem tl (by simpa using hlen) (by simpa [pushCount] using hpush), rfl⟩
      · have hc1 : (C_pop.image (List.cons none)).card ≤ 2 ^ L * Δ ^ (q + 1) :=
          Finset.card_image_le.trans hpop_card
        have hc2 : C_all_push.card ≤ Δ * (2 ^ L * Δ ^ q) := by
          calc C_all_push.card
              ≤ ∑ k ∈ (Finset.univ : Finset (Fin Δ)), (C_push.image (List.cons (some k))).card :=
                Finset.card_biUnion_le
            _ ≤ ∑ _k ∈ (Finset.univ : Finset (Fin Δ)), C_push.card :=
                Finset.sum_le_sum fun _ _ => Finset.card_image_le
            _ = Δ * C_push.card := by simp
            _ ≤ Δ * (2 ^ L * Δ ^ q) := Nat.mul_le_mul_left Δ hpush_card
        calc (C_pop.image (List.cons none) ∪ C_all_push).card
            ≤ (C_pop.image (List.cons none)).card + C_all_push.card := Finset.card_union_le _ _
          _ ≤ 2 ^ L * Δ ^ (q + 1) + Δ * (2 ^ L * Δ ^ q) := Nat.add_le_add hc1 hc2
          _ = 2 ^ (L + 1) * Δ ^ (q + 1) := by ring

/-- **Abstract Lattice Animal Counting Bound**:
    In any graph with neighbor map `nbrs : V → Finset V` of maximum degree `Δ`
    (with **no `[Fintype V]` assumption**), any finite collection `A` of connected
    vertex subsets of cardinality `n ≥ 1` containing a fixed root `v₀` satisfies
    `A.card ≤ (4 * Δ) ^ (n - 1)`. -/
theorem card_animals_le_four_mul_deg_pow
    {V : Type*} [DecidableEq V]
    (nbrs : V → Finset V) (Δ : ℕ)
    (hdeg : ∀ v, (nbrs v).card ≤ Δ)
    (v₀ : V) (n : ℕ) (_hn : 1 ≤ n)
    (A : Finset (Finset V))
    (hA : ∀ S ∈ A, v₀ ∈ S ∧ S.card = n ∧ IsConn nbrs S) :
    A.card ≤ (4 * Δ) ^ (n - 1) := by
  -- Build a partial neighbor indexing `step : V → Fin Δ → Option V` covering `nbrs v`.
  let step : V → Fin Δ → Option V := fun v k =>
    let l := (nbrs v).toList
    l[k.val]?
  have hcov : ∀ u v, v ∈ nbrs u → ∃ k : Fin Δ, step u k = some v := by
    intro u v hv
    have hmem : v ∈ (nbrs u).toList := Finset.mem_toList.mpr hv
    obtain ⟨idx, hidx, hget⟩ := List.getElem_of_mem hmem
    have hlt : idx < Δ := by
      have hlen : (nbrs u).toList.length = (nbrs u).card := Finset.length_toList _
      have := hdeg u
      omega
    refine ⟨⟨idx, hlt⟩, ?_⟩
    simp [step, List.getElem?_eq_getElem hidx, hget]
  obtain ⟨C, hC_mem, hC_card⟩ := card_dfs_codes_le Δ (2 * (n - 1)) (n - 1)
  have hsub : A ⊆ C.image (fun code => dfsExec step code [v₀] {v₀}) := by
    intro S hS
    obtain ⟨hv₀, hcard, hconn⟩ := hA S hS
    obtain ⟨code, hlen, hpush, hexec⟩ := exists_dfs_code nbrs step hcov S v₀ hv₀ hconn
    rw [hcard] at hlen hpush
    exact Finset.mem_image.mpr ⟨code, hC_mem code hlen hpush, hexec⟩
  calc A.card
      ≤ (C.image (fun code => dfsExec step code [v₀] {v₀})).card := Finset.card_le_card hsub
    _ ≤ C.card := Finset.card_image_le
    _ ≤ 2 ^ (2 * (n - 1)) * Δ ^ (n - 1) := hC_card
    _ = (4 * Δ) ^ (n - 1) := by
        rw [pow_mul]
        norm_num
        rw [← mul_pow]

/-! ### 2. Concrete 4D hypercubic site lattice `ℤ⁴` (`Δ = 8`, bound `32 ^ (n - 1)`) -/

/-- Sites of the 4D hypercubic lattice `ℤ⁴`. -/
abbrev Site4D := Fin 4 → ℤ

/-- Unit step vector `± e_μ` in direction `μ : Fin 4` with sign `s ∈ {+1, -1}`. -/
def unitStep4D (x : Site4D) (μ : Fin 4) (pos : Bool) : Site4D :=
  Function.update x μ (x μ + if pos then 1 else -1)

/-- The `8` nearest neighbors of a site `x ∈ ℤ⁴`. -/
def site4DNbrs (x : Site4D) : Finset Site4D :=
  (Finset.univ : Finset (Fin 4 × Bool)).image (fun p => unitStep4D x p.1 p.2)

theorem site4DNbrs_card_le (x : Site4D) : (site4DNbrs x).card ≤ 8 := by
  calc (site4DNbrs x).card
      ≤ (Finset.univ : Finset (Fin 4 × Bool)).card := Finset.card_image_le
    _ = 8 := by decide

theorem site4DNbrs_symm {x y : Site4D} (h : y ∈ site4DNbrs x) : x ∈ site4DNbrs y := by
  obtain ⟨⟨μ, b⟩, _, rfl⟩ := Finset.mem_image.mp h
  refine Finset.mem_image.mpr ⟨(μ, !b), Finset.mem_univ _, ?_⟩
  funext ν
  by_cases hν : ν = μ
  · subst hν; cases b <;> simp [unitStep4D]
  · simp [unitStep4D, hν]

/-- **4D site lattice animal bound**: any finite set of connected subsets of `ℤ⁴`
    of size `n ≥ 1` containing `x₀` has cardinality at most `32 ^ (n - 1)`. -/
theorem card_site4D_animals_le (x₀ : Site4D) (n : ℕ) (hn : 1 ≤ n)
    (A : Finset (Finset Site4D))
    (hA : ∀ S ∈ A, x₀ ∈ S ∧ S.card = n ∧ IsConn site4DNbrs S) :
    A.card ≤ 32 ^ (n - 1) := by
  simpa using card_animals_le_four_mul_deg_pow site4DNbrs 8 site4DNbrs_card_le x₀ n hn A hA

/-! ### 3. Concrete 4D plaquette-adjacency graph (`Δ = 20`, bound `80 ^ (n - 1)`) -/

/-- A directed link (edge) of the 4D hypercubic lattice: base site and direction. -/
structure Link4D where
  base : Site4D
  dir : Fin 4
deriving DecidableEq

/-- An unoriented plaquette of the 4D hypercubic lattice: base site and `μ < ν`. -/
structure Plaquette4D where
  base : Site4D
  μ : Fin 4
  ν : Fin 4
  hμν : μ < ν
deriving DecidableEq

/-- The `4` boundary links of a plaquette `(x, μ, ν)`. -/
def plaqLinks (p : Plaquette4D) : Finset Link4D :=
  { ⟨p.base, p.μ⟩,
    ⟨p.base, p.ν⟩,
    ⟨unitStep4D p.base p.ν true, p.μ⟩,
    ⟨unitStep4D p.base p.μ true, p.ν⟩ }

/-- Explicit, total version of the `6` plaquettes incident to a link `l`. -/
def plaqOfLinkDir (l : Link4D) (σ : Fin 4) (hσ : σ ≠ l.dir) (pos : Bool) : Plaquette4D :=
  let base := if pos then l.base else unitStep4D l.base σ false
  if h : l.dir < σ then ⟨base, l.dir, σ, h⟩
  else ⟨base, σ, l.dir, lt_of_le_of_ne (not_lt.mp h) hσ⟩

/-- The `6` plaquettes containing link `l`. -/
def plaqsAtLink (l : Link4D) : Finset Plaquette4D :=
  ((Finset.univ.erase l.dir).attach.product (Finset.univ : Finset Bool)).image
    (fun p => plaqOfLinkDir l p.1.1 (Finset.ne_of_mem_erase p.1.2) p.2)

theorem plaqsAtLink_card_le (l : Link4D) : (plaqsAtLink l).card ≤ 6 := by
  calc (plaqsAtLink l).card
      ≤ ((Finset.univ.erase l.dir).attach.product (Finset.univ : Finset Bool)).card :=
        Finset.card_image_le
    _ = 6 := by
        simp [Finset.card_product, Finset.card_erase_of_mem]

/-- The link-adjacent distinct plaquettes of `p` in 4D (`4` links × `5` other plaquettes = `20`). -/
def plaq4DNbrs (p : Plaquette4D) : Finset Plaquette4D :=
  (plaqLinks p).biUnion (fun l => (plaqsAtLink l).erase p)

private lemma mem_plaqsAtLink_of_mem_plaqLinks {p : Plaquette4D} {l : Link4D}
    (hl : l ∈ plaqLinks p) : p ∈ plaqsAtLink l := by
  simp only [plaqLinks, Finset.mem_insert, Finset.mem_singleton] at hl
  rcases hl with rfl | rfl | rfl | rfl
  · refine Finset.mem_image.mpr
      ⟨(⟨p.ν, Finset.mem_erase.mpr ⟨p.hμν.ne', Finset.mem_univ _⟩⟩, true),
        Finset.mem_product.mpr ⟨Finset.mem_attach _ _, Finset.mem_univ _⟩, ?_⟩
    simp [plaqOfLinkDir, p.hμν]
  · refine Finset.mem_image.mpr
      ⟨(⟨p.μ, Finset.mem_erase.mpr ⟨p.hμν.ne, Finset.mem_univ _⟩⟩, true),
        Finset.mem_product.mpr ⟨Finset.mem_attach _ _, Finset.mem_univ _⟩, ?_⟩
    simp [plaqOfLinkDir, not_lt.mpr p.hμν.le]
  · refine Finset.mem_image.mpr
      ⟨(⟨p.ν, Finset.mem_erase.mpr ⟨p.hμν.ne', Finset.mem_univ _⟩⟩, false),
        Finset.mem_product.mpr ⟨Finset.mem_attach _ _, Finset.mem_univ _⟩, ?_⟩
    have hbase : unitStep4D (unitStep4D p.base p.ν true) p.ν false = p.base := by
      funext k; by_cases hk : k = p.ν <;> simp [unitStep4D, hk]
    simp [plaqOfLinkDir, p.hμν, hbase]
  · refine Finset.mem_image.mpr
      ⟨(⟨p.μ, Finset.mem_erase.mpr ⟨p.hμν.ne, Finset.mem_univ _⟩⟩, false),
        Finset.mem_product.mpr ⟨Finset.mem_attach _ _, Finset.mem_univ _⟩, ?_⟩
    have hbase : unitStep4D (unitStep4D p.base p.μ true) p.μ false = p.base := by
      funext k; by_cases hk : k = p.μ <;> simp [unitStep4D, hk]
    simp [plaqOfLinkDir, not_lt.mpr p.hμν.le, hbase]

/-- Every 4D plaquette has at most `20` link-adjacent distinct plaquettes (`4 × 5 = 20`). -/
theorem plaq4DNbrs_card_le (p : Plaquette4D) : (plaq4DNbrs p).card ≤ 20 := by
  calc (plaq4DNbrs p).card
      ≤ ∑ l ∈ plaqLinks p, ((plaqsAtLink l).erase p).card := Finset.card_biUnion_le
    _ ≤ ∑ _l ∈ plaqLinks p, 5 := by
        refine Finset.sum_le_sum fun l hl => ?_
        have hmem := mem_plaqsAtLink_of_mem_plaqLinks hl
        rw [Finset.card_erase_of_mem hmem]
        have := plaqsAtLink_card_le l
        omega
    _ = (plaqLinks p).card * 5 := by simp
    _ ≤ 4 * 5 := by
        apply Nat.mul_le_mul_right 5
        unfold plaqLinks
        exact Finset.card_insert_le _ _ |>.trans (Nat.add_le_add_right
          (Finset.card_insert_le _ _ |>.trans (Nat.add_le_add_right
            (Finset.card_insert_le _ _ |>.trans (Nat.add_le_add_right (by simp) 1)) 1)) 1)
    _ = 20 := by norm_num

/-- **4D plaquette lattice animal bound**: any finite set of link-connected plaquette
    clusters of size `n ≥ 1` containing `p₀` has cardinality at most `80 ^ (n - 1)`. -/
theorem card_plaq4D_animals_le (p₀ : Plaquette4D) (n : ℕ) (hn : 1 ≤ n)
    (A : Finset (Finset Plaquette4D))
    (hA : ∀ S ∈ A, p₀ ∈ S ∧ S.card = n ∧ IsConn plaq4DNbrs S) :
    A.card ≤ 80 ^ (n - 1) := by
  simpa using card_animals_le_four_mul_deg_pow plaq4DNbrs 20 plaq4DNbrs_card_le p₀ n hn A hA

/-! ### 4. Geometric-series KP-readiness bound from the `80 ^ (n - 1)` count -/

/-- **KP-readiness bound for a single pinned plaquette `p₀`**:
    for any finite collection `A` of link-connected plaquette clusters containing `p₀`,
    if each cluster has weight `|w S| ≤ r ^ S.card` with `0 ≤ r` and `80 * r * exp a < 1`,
    then `∑ S ∈ A, |w S| * exp (a * S.card) ≤ (r * exp a) / (1 - 80 * r * exp a)`. -/
theorem kp_pinned_sum_le_of_plaq_bound
    (p₀ : Plaquette4D) (A : Finset (Finset Plaquette4D))
    (hA : ∀ S ∈ A, p₀ ∈ S ∧ 1 ≤ S.card ∧ IsConn plaq4DNbrs S)
    (w : Finset Plaquette4D → ℝ) (r a : ℝ)
    (hr : 0 ≤ r) (hw : ∀ S ∈ A, |w S| ≤ r ^ S.card)
    (hconv : 80 * (r * Real.exp a) < 1) :
    ∑ S ∈ A, |w S| * Real.exp (a * (S.card : ℝ)) ≤
      (r * Real.exp a) / (1 - 80 * (r * Real.exp a)) := by
  let q : ℝ := r * Real.exp a
  have hq_nn : 0 ≤ q := mul_nonneg hr (Real.exp_pos a).le
  have hterm_eq : ∀ S ∈ A, |w S| * Real.exp (a * (S.card : ℝ)) ≤ q ^ S.card := by
    intro S hS
    calc |w S| * Real.exp (a * (S.card : ℝ))
        ≤ r ^ S.card * Real.exp (a * (S.card : ℝ)) :=
          mul_le_mul_of_nonneg_right (hw S hS) (Real.exp_pos _).le
      _ = r ^ S.card * (Real.exp a) ^ S.card := by
          rw [mul_comm a (S.card : ℝ), Real.exp_natCast_mul]
      _ = q ^ S.card := by rw [← mul_pow]
  let N := A.sup Finset.card
  have hpart : ∑ S ∈ A, q ^ S.card =
      ∑ k ∈ Finset.range N, ∑ S ∈ A.filter (fun S => S.card = k + 1), q ^ (k + 1) := by
    symm
    have hrew : ∑ k ∈ Finset.range N, ∑ S ∈ A.filter (fun S => S.card = k + 1), q ^ (k + 1) =
        ∑ k ∈ Finset.range N, ∑ S ∈ A.filter (fun S => S.card = k + 1), q ^ S.card :=
      Finset.sum_congr rfl fun _ _ =>
        Finset.sum_congr rfl fun S hS => by rw [(Finset.mem_filter.mp hS).2]
    rw [hrew, ← Finset.sum_biUnion]
    · refine Finset.sum_congr ?_ (fun _ _ => rfl)
      ext S
      simp only [Finset.mem_biUnion, Finset.mem_range, Finset.mem_filter]
      constructor
      · rintro ⟨_, _, hS, _⟩; exact hS
      · intro hS
        have hpos : 1 ≤ S.card := (hA S hS).2.1
        have hle : S.card ≤ N := Finset.le_sup hS
        exact ⟨S.card - 1, by omega, hS, by omega⟩
    · intro k₁ _ k₂ _ hne
      change Disjoint _ _
      rw [Finset.disjoint_left]
      intro S h1 h2
      have e1 := (Finset.mem_filter.mp h1).2
      have e2 := (Finset.mem_filter.mp h2).2
      omega
  calc ∑ S ∈ A, |w S| * Real.exp (a * (S.card : ℝ))
      ≤ ∑ S ∈ A, q ^ S.card := Finset.sum_le_sum hterm_eq
    _ = ∑ k ∈ Finset.range N, ∑ S ∈ A.filter (fun S => S.card = k + 1), q ^ (k + 1) := hpart
    _ ≤ ∑ k ∈ Finset.range N, (80 : ℝ) ^ k * q ^ (k + 1) := by
        refine Finset.sum_le_sum fun k _ => ?_
        simp only [Finset.sum_const, nsmul_eq_mul]
        have hcnt := card_plaq4D_animals_le p₀ (k + 1) (Nat.succ_pos k)
          (A.filter (fun S => S.card = k + 1))
          (fun S hS =>
            let ⟨hS_in, hcard⟩ := Finset.mem_filter.mp hS
            ⟨(hA S hS_in).1, hcard, (hA S hS_in).2.2⟩)
        have hcntR : ((A.filter (fun S => S.card = k + 1)).card : ℝ) ≤ (80 : ℝ) ^ k := by
          exact_mod_cast (by simpa using hcnt)
        exact mul_le_mul_of_nonneg_right hcntR (pow_nonneg hq_nn _)
    _ = q * ∑ k ∈ Finset.range N, (80 * q) ^ k := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun k _ => ?_
        rw [mul_pow, pow_succ]
        ring
    _ ≤ q * (1 - 80 * q)⁻¹ := by
        refine mul_le_mul_of_nonneg_left ?_ hq_nn
        have hlt : 80 * q < 1 := hconv
        have hnn : 0 ≤ 80 * q := by positivity
        have hgeom : ∑ k ∈ Finset.range N, (80 * q) ^ k = (1 - (80 * q) ^ N) / (1 - 80 * q) := by
          rw [geom_sum_eq hlt.ne N]
          have hne : 80 * q - 1 ≠ 0 := by linarith
          have hne' : 1 - 80 * q ≠ 0 := by linarith
          field_simp [hne, hne']
          ring
        rw [hgeom, ← one_div]
        apply div_le_div_of_nonneg_right _ (by linarith)
        have : 0 ≤ (80 * q) ^ N := pow_nonneg hnn N
        linarith
    _ = q / (1 - 80 * q) := div_eq_mul_inv q (1 - 80 * q) |>.symm

end LatticeGauge.LatticeAnimal
