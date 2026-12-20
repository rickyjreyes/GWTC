import Std

-- A positive leading term and positive gradient term forbid zero
-- on a nonnegative spectral ray. Analytic sign inputs remain explicit.
theorem phaseGap {X : Type} (positive : X → Prop) (add : X → X → X)
    (zero p q : X) (closed : ∀ x y, positive x → positive y → positive (add x y))
    (strict : ¬ positive zero) (hp : positive p) (hq : positive q) :
    add p q ≠ zero := by
  intro e
  have h := closed p q hp hq
  rw [e] at h
  exact strict h

-- A change of origin still solves any translation-equivariant equation.
theorem originFreedom {X : Type} (solution : X → Prop) (shift : X → X)
    (invariant : ∀ x, solution x → solution (shift x))
    (x : X) (hx : solution x) (different : shift x ≠ x) :
    ∃ y, solution y ∧ y ≠ x := ⟨shift x, invariant x hx, different⟩

#print axioms phaseGap
#print axioms originFreedom
