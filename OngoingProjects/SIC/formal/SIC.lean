/- The two general reductions used by the Weyl-Heisenberg verifier and a
   concrete nine-vector SIC over Z[ω], with ω² + ω + 1 = 0. Core Lean only. -/
namespace PureMathProofs.SIC

/-- After denominator clearing, every embedding above the split prime contributes
    the modulus to the norm. An upper bound at every archimedean embedding
    gives the competing bound. Both estimates are inputs to this theorem. -/
theorem norm_vanishes {A : Type} (zero : A) (norm : A → Int)
    (faithful : ∀ a, norm a = 0 → a = zero) (a : A)
    (bound modulus degree : Nat) (positive : 0 < degree)
    (split : modulus ^ degree ∣ (norm a).natAbs)
    (height : (norm a).natAbs ≤ bound ^ degree)
    (small : bound < modulus) : a = zero := by
  apply faithful
  apply Decidable.byContradiction
  intro h
  have lower := Nat.le_of_dvd (Int.natAbs_pos.mpr h) split
  exact Nat.not_lt_of_ge (Nat.le_trans lower height)
    (Nat.pow_lt_pow_left small (Nat.ne_of_gt positive))

/-- Covariance reduces the off-diagonal overlaps to one row of the Gram
    matrix. The indexing set can be any displacement group. -/
theorem orbit_criterion {I A B : Type} (zero : I) (sub : I → I → I)
    (sep : ∀ i j, sub i j = zero → i = j)
    (v : I → A) (overlap : A → A → B) (target : B)
    (cov : ∀ i j, overlap (v i) (v j) = overlap (v zero) (v (sub i j))) :
    (∀ i j, i ≠ j → overlap (v i) (v j) = target) ↔
    (∀ j, j ≠ zero → overlap (v zero) (v j) = target) := by
  constructor
  · intro h j hj
    exact h zero j (Ne.symm hj)
  · intro h i j hij
    rw [cov]
    exact h _ (fun h0 => hij (sep i j h0))

inductive Trit where
  | z | o | t
  deriving DecidableEq

open Trit

/-- Pairs encode a + b ω. -/
abbrev E := Int × Int

def innerTerm (u v : E) : E :=
  (u.1*v.1 + u.2*v.2 - u.2*v.1, u.1*v.2 - u.2*v.1)

def root : Trit → E
  | z => (1,0)
  | o => (0,1)
  | t => (-1,-1)

def ket (i k : Trit) : E × E × E :=
  let w := root k
  let m := (-w.1,-w.2)
  match i with
  | z => ((0,0),(1,0),m)
  | o => (m,(0,0),(1,0))
  | t => ((1,0),m,(0,0))

def gramSq (i k j l : Trit) : Int :=
  let u := ket i k
  let v := ket j l
  let x := innerTerm u.1 v.1
  let y := innerTerm u.2.1 v.2.1
  let z' := innerTerm u.2.2 v.2.2
  let a := x.1+y.1+z'.1
  let b := x.2+y.2+z'.2
  a*a - a*b + b*b

/-- The diagonal is 4 and every off-diagonal entry is 1, so division
    by the squared norm product gives 1/4 for distinct rays. -/
theorem hesse_gram (i k j l : Trit) :
    gramSq i k j l = if i = j ∧ k = l then 4 else 1 := by
  cases i <;> cases k <;> cases j <;> cases l <;> rfl

end PureMathProofs.SIC
