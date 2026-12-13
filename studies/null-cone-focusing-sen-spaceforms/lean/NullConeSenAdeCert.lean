prelude
import Init.Data.Int.Basic

/- Rational equalities below use cross multiplication with positive denominators.
   All the constructions here use a single narrow import. -/
namespace NullCone

def equalQ (a b c d : Int) : Prop := 0 < b ∧ 0 < d ∧ a*d = c*b

/-- Sen (1.2), (1.4), zero charge. In order of increasing spin, the local
    numerators have denominator 180 and the area coefficients denominator 360. -/
theorem heatKernel :
    equalQ 2 (90*2) 1 90 ∧ equalQ 7 (90*2) 7 180 ∧ equalQ (-26) (90*2) (-13) 90 ∧
    equalQ (-233) (2*90*2) (-233) 360 ∧ equalQ 424 (90*2) 106 45 ∧
    equalQ 848 180 212 45 := by
  unfold equalQ
  decide

/-- The coefficient in (5.97), then band integration, modular ratio and
    conversion to mass density. Each argument is a numerator or denominator. -/
def chain (e d qn qd m : Int) : Prop :=
  equalQ (e + 90) 90 d 90 ∧ equalQ d (d + 45) qn qd ∧
  equalQ (d - 90 + 45) 90 m 90

theorem sen :
    equalQ (53*64) (45*16) 212 45 ∧
    equalQ (212 - 45) (2*45) 167 90 ∧
    chain 167 257 257 302 212 ∧ equalQ 212 90 106 45 := by
  unfold chain equalQ
  decide

/-- Move the subtraction outside the half as a deliberate transcription error. -/
theorem misplacedParenthesis :
    equalQ (212 - 2*45) (2*45) 122 90 ∧
    chain 122 212 212 257 167 ∧
    equalQ (122 - 167) 90 (-1) 2 ∧ equalQ (212 - 257) 90 (-1) 2 ∧
    equalQ (167 - 212) 90 (-1) 2 ∧ equalQ (212*302-257*257) (257*302) (-2025) 77614 ∧
    ¬equalQ 167 90 106 45 := by
  unfold chain equalQ
  decide

/- A finite shear and matter form on signed coordinates with a common
   denominator suppressed. The non-negativity argument holds at every scale. -/
theorem sumNN {x y : Int} (hx : Int.NonNeg x) (hy : Int.NonNeg y) :
    Int.NonNeg (x + y) := by
  cases hx
  cases hy
  exact Int.NonNeg.mk _

theorem squareNN (x : Int) : Int.NonNeg (x*x) := by
  cases x <;> exact Int.NonNeg.mk _

def xi (x y z : Int) := (x-y)*(x-y) + 4*((y-z)*(y-z)) + x*x + z*z

theorem focusing (x y z : Int) : 0 ≤ xi x y z := by
  have mid : Int.NonNeg (4*((y-z)*(y-z))) := by
    generalize eq : (y-z)*(y-z) = u
    have h := eq ▸ squareNN (y-z)
    cases h
    exact Int.NonNeg.mk _
  have h : Int.NonNeg (xi x y z) :=
    sumNN (sumNN (sumNN (squareNN (x-y)) mid) (squareNN x)) (squareNN z)
  generalize xi x y z = u at *
  cases h
  exact Int.NonNeg.mk _

/-- The leading continuants and a first-order attenuation that changes sign. -/
theorem sylvester :
    (2 : Int) > 0 ∧ (2*5 - (-1)*(-1) : Int) = 9 ∧
    (5*9 - (-4)*(-4)*2 : Int) = 13 ∧
    xi 1 0 1 = 7 ∧ 1 - xi 1 0 1 < 0 := by decide

/-- Increasing energy decreases 1/(1+energy), in cleared form. -/
theorem attenuation (u v : Nat) (h : u ≤ v) : 1 + u ≤ 1 + v :=
  Nat.add_le_add_left h 1

/-- For c>0, n=k+2, clear denominators in the telescoping comparison
    1/(1+c n²) ≤ (1/(n−1) − 1/n)/c. The ray (n,0,n) has c=7. -/
theorem telescopingBound (c k : Nat) :
    c*(k+2)*(k+1) ≤ 1 + c*(k+2)*(k+2) :=
  Nat.le_trans (Nat.mul_le_mul_left _ (Nat.le_succ _)) (Nat.le_add_left _ 1)

/- Binary64, using integer significands. The input binade [1,2) has
   spacing 1/S. The sum of the two rounded squares lies in [2,4). -/
def S : Nat := 2^52
def xSig : Nat := S + 47453120
def ySig : Nat := S + 47453146
def xxSig : Nat := S + 2*47453120
def yySig : Nat := S + 2*47453146 + 1
def xySig : Nat := S + 47453120 + 47453146 + 1
def sumSig : Nat := S + 47453120 + 47453146

/-- The rounded product p/S is strictly within half an ulp of (a/S)(b/S). -/
def productCell (a b p : Nat) : Prop :=
  S < p ∧ p < 2*S ∧ 2*p*S < 2*a*b + S ∧ 2*a*b < 2*p*S + S

theorem rounding :
    S < xSig ∧ xSig < 2*S ∧ S < ySig ∧ ySig < 2*S ∧
    productCell xSig xSig xxSig ∧ productCell ySig ySig yySig ∧
    productCell xSig ySig xySig ∧
    S < sumSig ∧ sumSig < 2*S ∧ xxSig + yySig = 2*sumSig + 1 ∧
    sumSig % 2 = 0 := by
  unfold productCell
  decide

/-- In units 1/S² exactly, versus 1/S after products and a ties-to-even sum. -/
theorem cancellation :
    xSig*xSig + ySig*ySig = 2*xSig*ySig + 676 ∧
    (2 * Int.ofNat sumSig - 2 * Int.ofNat xySig) = -2 := by decide

/- Derive associativity directly to keep the proofs independent of
   propositional extensionality. -/
theorem mulAssoc (a b c : Nat) : a * b * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

theorem addMul (a b c : Nat) : (a+b)*c = a*c + b*c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

/-- At H=diag(2,1/2), the tangent has H⁻¹V = [[a,b],[4b,−a]].
    The two diagonal entries of its square give twice the shear term.
    Common denominators in a,b cancel. -/
theorem tangentMetric (a b : Int) :
    (a*a + b*(4*b)) + ((-a)*(-a) + (4*b)*b) =
      (a*a + 4*(b*b)) + (a*a + 4*(b*b)) := by
  have ha : (-a)*(-a) = a*a := by
    cases a with
    | ofNat n => cases n <;> rfl
    | negSucc n => rfl
  have hb : (4*b)*b = 4*(b*b) := by
    cases b with
    | ofNat n => exact congrArg Int.ofNat (mulAssoc 4 n n)
    | negSucc n => exact congrArg Int.ofNat (mulAssoc 4 (n+1) (n+1))
  have hc : b*(4*b) = (4*b)*b := by
    cases b with
    | ofNat n => exact congrArg Int.ofNat (Nat.mul_comm n (4*n))
    | negSucc n => exact congrArg Int.ofNat (Nat.mul_comm (n+1) (4*(n+1)))
  rw [ha, hc, hb]

/- Geometric inputs are the ADE table and the unit quaternion bracket.
   The left-invariant frame descends under the left action. -/
theorem leftEquivariant {G : Type} (mul : G → G → G)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)) (h g e : G) :
    mul (mul h g) e = mul h (mul g e) := assoc h g e

abbrev Vec := Int × Int × Int
def i : Vec := (1,0,0)
def j : Vec := (0,1,0)
def k : Vec := (0,0,1)

def cross (u v : Vec) : Vec :=
  (u.2.1*v.2.2-u.2.2*v.2.1, u.2.2*v.1-u.1*v.2.2, u.1*v.2.1-u.2.1*v.1)

def subVec (u v : Vec) : Vec := (u.1-v.1, u.2.1-v.2.1, u.2.2-v.2.2)

/-- Columns of R times curl on the dual basis, from the negative bracket.
    The scalar part of the imaginary quaternion commutator cancels. -/
def curlColumn (u v : Vec) := subVec (cross v u) (cross u v)

theorem curlFrame :
    curlColumn j k = (-2,0,0) ∧ curlColumn k i = (0,-2,0) ∧
    curlColumn i j = (0,0,-2) := ⟨rfl,rfl,rfl⟩

def dot (u v : Vec) := u.1*v.1 + u.2.1*v.2.1 + u.2.2*v.2.2

/-- The real and imaginary directions at phase zero are orthogonal,
    with equal length and flux along the negative third axis. -/
theorem nullFrame :
    let b : Vec := (0,-1,0)
    dot i b = 0 ∧ dot i i = 1 ∧ dot b b = 1 ∧ cross i b = (0,0,-1) :=
  ⟨rfl,rfl,rfl,rfl⟩

/-- For h = i and e = j, right translation would interchange these products. -/
theorem rightObstruction : (cross i j).2.2 ≠ (cross j i).2.2 := by decide

inductive ADE where
  | cyclic (n : Nat)
  | dihedral (m : Nat)
  | tetra
  | octa
  | icosa

def order : ADE → Nat
  | .cyclic n => n
  | .dihedral m => 4*m
  | .tetra => 24
  | .octa => 48
  | .icosa => 120

def degrees : ADE → Nat × Nat × Nat
  | .cyclic n => (2,n,n)
  | .dihedral m => (4,2*m,2*m+2)
  | .tetra => (6,8,12)
  | .octa => (8,12,18)
  | .icosa => (12,20,30)

/-- The cancelled factor (1-t^n)/(1-t) at t=1, by geometric summation. -/
def geometric (t : Nat) : Nat → Nat
  | 0 => 0
  | n+1 => geometric t n * t + 1

/-- Polynomial cancellation with negative terms moved across the equality. -/
theorem geometricCancellation (t n : Nat) :
    geometric t n + t^n = geometric t n * t + 1 := by
  induction n with
  | zero =>
    change 0 + 1 = 0 * t + 1
    rw [Nat.zero_mul]
  | succ n ih =>
    change geometric t n * t + 1 + t^n * t = (geometric t n * t + 1) * t + 1
    rw [Nat.add_right_comm, ← addMul, ih]

theorem geometricOne (n : Nat) : geometric 1 n = n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change geometric 1 n * 1 + 1 = n + 1
    rw [Nat.mul_one, ih]

def residue (g : ADE) : Prop := 2 * order g = (degrees g).1 * (degrees g).2.1

/-- The integer identity also holds for the degenerate parameters.
    Divide only at positive order. Cyclic order can be odd. -/
theorem molien (g : ADE) : residue g := by
  cases g with
  | cyclic _ => rfl
  | dihedral m =>
    change 2 * (4*m) = 4 * (2*m)
    rw [← mulAssoc, ← mulAssoc]
  | tetra => rfl
  | octa => rfl
  | icosa => rfl

theorem numeratorDegree (g : ADE) : (degrees g).2.2 + 2 = (degrees g).1 + (degrees g).2.1 := by
  cases g with
  | cyclic n => exact Nat.add_comm n 2
  | dihedral m => exact Nat.add_comm (2*m) 4
  | tetra => rfl
  | octa => rfl
  | icosa => rfl

/-- In SU(2) the unique involution is -1. These orders are even. -/
theorem halfTurnOrders (s m : Nat) :
    order (.cyclic (2*s)) = 2*s ∧ order (.dihedral m) = 2*(2*m) ∧
    order .tetra = 2*12 ∧ order .octa = 2*24 ∧ order .icosa = 2*60 :=
  ⟨rfl, mulAssoc 2 2 m, rfl,rfl,rfl⟩

def commonData (g : ADE) (half : Nat) : Prop :=
  residue g ∧ order g = 2*half ∧ curlColumn j k = (-2,0,0) ∧
  curlColumn k i = (0,-2,0) ∧ curlColumn i j = (0,0,-2)

theorem nonUnique :
    commonData .tetra 12 ∧ commonData .icosa 60 ∧ order .tetra ≠ order .icosa :=
  ⟨⟨molien _, rfl, curlFrame⟩, ⟨molien _, rfl, curlFrame⟩, by decide⟩

/-- Absolute determinant from the abelianised binary triangle presentation
    for the spherical triples. -/
def detTriangle (p q r : Nat) := p*q + (p+q)*r - (p*q)*r

def abOrder : ADE → Nat
  | .cyclic n => n
  | .dihedral m => detTriangle 2 2 m
  | .tetra => detTriangle 2 3 3
  | .octa => detTriangle 2 3 4
  | .icosa => detTriangle 2 3 5

theorem addSub (a b : Nat) : a+b-b = a := by
  induction b with
  | zero => rfl
  | succ b ih => exact (Nat.succ_sub_succ (a+b) b).trans ih

theorem binaryAbelianisation (m : Nat) :
    abOrder (.dihedral m) = 4 ∧ abOrder .tetra = 3 ∧
    abOrder .octa = 2 ∧ abOrder .icosa = 1 :=
  ⟨addSub 4 (4*m), rfl, rfl, rfl⟩

theorem perfectSelector (g : ADE) (h : 1 < order g) :
    abOrder g = 1 ↔ g = .icosa := by
  constructor
  case mp =>
    intro eq
    cases g with
    | cyclic n => exact False.elim (Nat.ne_of_gt h eq)
    | dihedral m =>
      rw [(binaryAbelianisation m).1] at eq
      exact False.elim ((by decide : (4 : Nat) ≠ 1) eq)
    | tetra => exact False.elim ((by decide : (3 : Nat) ≠ 1) eq)
    | octa => exact False.elim ((by decide : (2 : Nat) ≠ 1) eq)
    | icosa => rfl
  case mpr =>
    intro eq
    rw [eq]
    rfl

/- Zonal moments. Store 8 times the squared first coordinate as an
   integer pair for a+b√5. Multiplicities come from the vertex orbits.
   Antipodal symmetry cancels odd degrees. -/
abbrev Pair := Int × Int

def pairMul (x y : Pair) : Pair :=
  (x.1*y.1+5*x.2*y.2, x.1*y.2+x.2*y.1)

def pairPow (x : Pair) : Nat → Pair
  | 0 => (1,0)
  | n+1 => pairMul (pairPow x n) x

def sumPowers (n : Nat) : List (Int × Pair) → Pair
  | .nil => (0,0)
  | .cons (w,x) rest =>
    let y := pairPow x n
    let z := sumPowers n rest
    (w*y.1+z.1, w*y.2+z.2)

def tetra : List (Int × Pair) :=
  .cons (2,(8,0)) (.cons (16,(2,0)) (.cons (6,(0,0)) .nil))

def octa : List (Int × Pair) :=
  .cons (12,(4,0)) (.cons (12,(0,0)) tetra)

def icosa : List (Int × Pair) :=
  .cons (24,(3,1)) (.cons (24,(3,-1)) (.cons (24,(2,0)) (.cons (24,(0,0)) tetra)))

/-- For the normalised sphere measure, multiply by (2n+1)/(2n+4)
    to pass from degree 2n to degree 2n+2. -/
def sphere : Nat → Nat × Nat
  | 0 => (1,1)
  | n+1 => ((2*n+1)*(sphere n).1, (2*n+4)*(sphere n).2)

def momentAt (table : List (Int × Pair)) (size n : Nat) (num den : Nat) : Prop :=
  (sumPowers n table).2 = 0 ∧
  (sumPowers n table).1 * Int.ofNat den = Int.ofNat (size * 8^n * num)

def agrees (table : List (Int × Pair)) (size n : Nat) : Prop :=
  momentAt table size n (sphere n).1 (sphere n).2

theorem tetraMoments :
    agrees tetra 24 0 ∧ agrees tetra 24 1 ∧ agrees tetra 24 2 ∧
    ¬agrees tetra 24 3 ∧ momentAt tetra 24 3 3 32 := by
  unfold agrees momentAt
  decide

theorem octaMoments :
    agrees octa 48 0 ∧ agrees octa 48 1 ∧ agrees octa 48 2 ∧ agrees octa 48 3 ∧
    ¬agrees octa 48 4 ∧ momentAt octa 48 4 15 256 := by
  unfold agrees momentAt
  decide

theorem icosaMoments :
    agrees icosa 120 0 ∧ agrees icosa 120 1 ∧ agrees icosa 120 2 ∧
    agrees icosa 120 3 ∧ agrees icosa 120 4 ∧ agrees icosa 120 5 ∧
    ¬agrees icosa 120 6 ∧ momentAt icosa 120 6 133 4096 ∧
    (sphere 6).1 * 4096 = (sphere 6).2 * 132 := by
  unfold agrees momentAt
  decide

/- Finite support. For D = D_B > 0 this is the diagonal of Q_B minus the
   vacuum projector. Split off its first nonzero entry as a norm witness. -/
def diag (D n : Nat) : Nat :=
  if n = D then 1 else if D < n ∧ n % D = 0 then 1 else 0

theorem cutoff (D M : Nat) : (∀ n, n ≤ M → diag D n = 0) ↔ M < D := by
  constructor
  case mp =>
    intro h
    apply Nat.lt_of_not_ge
    intro le
    have u := h D le
    unfold diag at u
    rw [ite_eq_left rfl] at u
    exact Nat.add_one_ne_zero 0 u
  case mpr =>
    intro h n hn
    have lt := Nat.lt_of_le_of_lt hn h
    unfold diag
    rw [ite_eq_right (Nat.ne_of_lt lt), ite_eq_right (fun t => Nat.lt_asymm lt t.1)]

theorem normWitness (D M : Nat) (h : D ≤ M) : (∀ n, diag D n ≤ 1) ∧ (D ≤ M ∧ diag D D = 1) := by
  refine ⟨?_, h, ite_eq_left rfl⟩
  intro n
  unfold diag
  split
  case isTrue => exact Nat.le_refl _
  case isFalse =>
    split
    case isTrue => exact Nat.le_refl _
    case isFalse => exact Nat.zero_le _

def tail (D : Nat) : List (Nat × Nat) → Nat
  | .nil => 0
  | .cons (n,w) rest => diag D n * w + tail D rest

def moment : List (Nat × Nat) → Nat
  | .nil => 0
  | .cons (n,w) rest => n * w + moment rest

theorem markov (D : Nat) (xs : List (Nat × Nat)) : D * tail D xs ≤ moment xs := by
  induction xs with
  | nil => exact Nat.le_refl _
  | cons p xs ih =>
    cases p with
    | mk n w =>
      change D * (diag D n * w + tail D xs) ≤ n*w + moment xs
      rw [Nat.mul_add]
      apply Nat.add_le_add _ ih
      unfold diag
      split
      case isTrue eq =>
        rw [Nat.one_mul, eq]
        exact Nat.le_refl _
      case isFalse =>
        split
        case isTrue hp =>
          rw [Nat.one_mul]
          exact Nat.mul_le_mul_right w (Nat.le_of_lt hp.1)
        case isFalse =>
          rw [Nat.zero_mul, Nat.mul_zero]
          exact Nat.zero_le _

/-- q is the vacuum weight, xs holds (occupation,weight) for the remaining
    mass. Divide by the common total to normalise. For q>0 and D>0 the
    inequality reads F (q D + μ) ≥ q D with F = q/(q + tail). -/
theorem fidelity (D q : Nat) (xs : List (Nat × Nat)) :
    (q + tail D xs) * (q*D) ≤ q * (q*D + moment xs) := by
  rw [addMul, Nat.mul_add, Nat.mul_comm (tail D xs) _, mulAssoc q D]
  exact Nat.add_le_add_left (Nat.mul_le_mul_left q (markov D xs)) _

def exampleLaw : List (Nat × Nat) := .cons (6,3) .nil

theorem sharp :
    tail 6 exampleLaw = 3 ∧ moment exampleLaw = 18 ∧
    (2 + tail 6 exampleLaw) * (2*6) = 2 * (2*6 + moment exampleLaw) :=
  ⟨rfl,rfl,rfl⟩

/- Assign to each label an invertible map from a common reference.
   An address translation, phase flow and amplitude rescaling combine
   this way. Neither the labels nor their sequence need be ordered. -/
section Transport

variable {I A X : Type} (γ : I → A) (toLabel fromLabel : A → X → X)

def transport (a b : I) (x : X) := toLabel (γ b) (fromLabel (γ a) x)

theorem identityArrow (rightInv : ∀ t x, toLabel t (fromLabel t x) = x) (a : I) (x : X) :
    transport γ toLabel fromLabel a a x = x := rightInv _ _

theorem compose (leftInv : ∀ t x, fromLabel t (toLabel t x) = x) (a b c : I) (x : X) :
    transport γ toLabel fromLabel b c (transport γ toLabel fromLabel a b x) =
      transport γ toLabel fromLabel a c x := by
  unfold transport
  rw [leftInv]

theorem inverseArrow (leftInv : ∀ t x, fromLabel t (toLabel t x) = x)
    (rightInv : ∀ t x, toLabel t (fromLabel t x) = x) (a b : I) (x : X) :
    transport γ toLabel fromLabel b a (transport γ toLabel fromLabel a b x) = x :=
  (compose γ toLabel fromLabel leftInv a b a x).trans
    (identityArrow γ toLabel fromLabel rightInv a x)

theorem groupoidAssoc (leftInv : ∀ t x, fromLabel t (toLabel t x) = x)
    (a b c d : I) (x : X) :
    transport γ toLabel fromLabel c d (transport γ toLabel fromLabel a c x) =
      transport γ toLabel fromLabel b d (transport γ toLabel fromLabel a b x) :=
  (compose γ toLabel fromLabel leftInv a c d x).trans
    (compose γ toLabel fromLabel leftInv a b d x).symm

end Transport

#print axioms heatKernel
#print axioms sen
#print axioms misplacedParenthesis
#print axioms sumNN
#print axioms squareNN
#print axioms focusing
#print axioms sylvester
#print axioms attenuation
#print axioms telescopingBound
#print axioms rounding
#print axioms cancellation
#print axioms mulAssoc
#print axioms addMul
#print axioms tangentMetric
#print axioms leftEquivariant
#print axioms curlFrame
#print axioms nullFrame
#print axioms rightObstruction
#print axioms geometricCancellation
#print axioms geometricOne
#print axioms molien
#print axioms numeratorDegree
#print axioms halfTurnOrders
#print axioms nonUnique
#print axioms addSub
#print axioms binaryAbelianisation
#print axioms perfectSelector
#print axioms tetraMoments
#print axioms octaMoments
#print axioms icosaMoments
#print axioms cutoff
#print axioms normWitness
#print axioms markov
#print axioms fidelity
#print axioms sharp
#print axioms identityArrow
#print axioms compose
#print axioms inverseArrow
#print axioms groupoidAssoc
end NullCone
