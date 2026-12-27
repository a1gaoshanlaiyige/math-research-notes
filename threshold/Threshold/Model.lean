import Threshold.Basic

namespace Threshold

variable {G L : Type} [Group G] [CommGroup L] {A B C D : Subgroup G}

/-- The five edge entries and the two equations in the abelianization. -/
structure Diagram (A B C D : Subgroup G) (L : Type) [CommGroup L] where
  x : L →* G
  y : L →* G
  z : L →* G
  t : L →* G
  k : L →* G
  mx : ∀ f, x f ∈ A ⊓ B
  my : ∀ f, y f ∈ A ⊓ C
  mz : ∀ f, z f ∈ B ⊓ C
  mt : ∀ f, t f ∈ A ⊓ D
  mk' : ∀ f, k f ∈ B ⊓ D
  ma : ∀ f, x f * y f * (t f)⁻¹ ∈ W G
  mb : ∀ f, x f * (z f)⁻¹ * (k f)⁻¹ ∈ W G

namespace Diagram
variable (d : Diagram A B C D L)

def a (f : L) := d.x f * d.y f * (d.t f)⁻¹
def b (f : L) := d.x f * (d.z f)⁻¹ * (d.k f)⁻¹
def α (f g : L) := ⁅d.a f, d.z g⁆
def β (f g : L) := ⁅d.b f, d.y g⁆
def u (f g h : L) := ⁅⁅d.x f, d.y g⁆, d.z h⁆

structure Laws : Prop where
  pa : ∀ f g h, d.α (f*g) h = d.α f h * d.α g h * d.u f g h
  pb : ∀ f g h, d.β (f*g) h = d.β f h * d.β g h * d.u f g h
  cyc : ∀ f g h, d.u f g h * d.u g h f * d.u h f g = 1
  symm : ∀ f g, d.α f g * (d.β f g)⁻¹ = d.α g f * (d.β g f)⁻¹

end Diagram

end Threshold
