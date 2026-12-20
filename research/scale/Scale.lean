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

-- Abstract incompatibility used after analytic continuation.
-- The extension, a uniform bound and growth beyond it are hypotheses.
theorem noExtendedWeight {S X : Type} (le : X → X → Prop)
    (weight growth : S → X) (bound : X)
    (bounded : ∀ s, le (weight s) bound)
    (escapes : ∃ s, ¬ le (growth s) bound) :
    ¬ (∀ s, weight s = growth s) := by
  intro identity
  obtain ⟨s, hs⟩ := escapes
  apply hs
  rw [← identity s]
  exact bounded s

#print axioms noExtendedWeight

-- Generic cancellation after the imaginary part is factored.
theorem noSpiral {X : Type} (mul : X → X → X) (zero four k normSq : X)
    (domain : ∀ x y, x ≠ zero → y ≠ zero → mul x y ≠ zero)
    (four_ne : four ≠ zero) (strict : k ≠ zero → normSq ≠ zero)
    (eq : mul (mul four k) normSq = zero) : k = zero := by
  by_cases h : k = zero
  · exact h
  exact False.elim (domain _ _ (domain _ _ four_ne h) (strict h) eq)

-- A repeated three-term relation at geometric nodes with ratio 2.
theorem threeNodes (a b c : Int) (x : a+b+c=0)
    (y : a+2*b+4*c=0) (z : a+4*b+16*c=0) : a=0 ∧ b=0 ∧ c=0 := by
  omega

#print axioms noSpiral
#print axioms threeNodes
