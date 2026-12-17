import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
Quantitative lemmas for the distant-torus argument.
The continuum equations, elliptic existence and horizon construction are
proved in the accompanying text and are outside this formalization.
-/

namespace PC2457

/-- The centrifugal barrier with a 0.01 allowance in both the energy and
angular momentum approximations. The factor x² is cleared first. -/
theorem inner_gap (x e : ℝ) (hx : 0 < x) (hx' : x ≤ 3 / 50)
    (energy : (49 / 100 : ℝ)^2 / 2 - (23 / 20) * x - (3 / 50) * x^2 ≤ e * x^2) :
    0 < e := by
  by_contra! hn
  have h := mul_nonpos_of_nonpos_of_nonneg hn (sq_nonneg x)
  nlinarith [mul_le_mul_of_nonneg_left hx' hx.le]

theorem outer_gap (x e : ℝ) (hx : 18 ≤ x)
    (energy : -(23 / 20 : ℝ) - (3 / 50) * x ≤ e * x) :
    -(1 / 5 : ℝ) < e := by
  by_contra! hn
  have ht := mul_le_mul_of_nonneg_right hn (show 0 ≤ x by linarith)
  linarith

/-- At the equatorial unit radius there is room for both meridional and
azimuthal momentum while the energy hits the center of the bump. -/
theorem phase_room (a d : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 3 / 20)
    (hd : |d| ≤ 1 / 20) :
    ∃ k : ℝ, 2/5 < k ∧ k < 4/5 ∧
      k + (13 / 20 : ℝ)^2 / 2 - 1 - a + d = -1/4 := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp hd
  refine ⟨3/4 + a - d - (13 / 20 : ℝ)^2 / 2, ?_, ?_, ?_⟩
  · linarith
  · linarith
  · ring

/-- Select the finite number of rings before the radius ratio. -/
theorem select_scales (Cself Cfar : ℝ) :
    ∃ n : ℕ, 0 < n ∧ Cself * (3/20) / n < 1/100 ∧
    ∃ A : ℝ, 2000 < A ∧ Cfar / A < 1/50 := by
  obtain ⟨n,hn⟩ := exists_nat_gt (max (15 * Cself) 0)
  have hn₀ : 0 < (n : ℝ) := lt_of_le_of_lt (le_max_right _ _) hn
  have hn₁ : 15 * Cself < (n : ℝ) := lt_of_le_of_lt (le_max_left _ _) hn
  let A := max (50 * Cfar) 2000 + 1
  have hA : 2000 < A := by unfold A; linarith [le_max_right (50 * Cfar) 2000]
  refine ⟨n, by exact_mod_cast hn₀, (div_lt_iff₀ hn₀).2 ?_, A, hA,
    (div_lt_iff₀ (show 0 < A by linarith)).2 ?_⟩
  · linarith
  · unfold A
    linarith [le_max_left (50 * Cfar) 2000]

theorem shell_invariance (self far remainder : ℝ) (hs : |self| ≤ 1/100)
    (hf : |far| ≤ 1/50) (hr : |remainder| ≤ 1/100) :
    |self + far + remainder| < 1/20 := by
  obtain ⟨hs₁,hs₂⟩ := abs_le.mp hs
  obtain ⟨hf₁,hf₂⟩ := abs_le.mp hf
  obtain ⟨hr₁,hr₂⟩ := abs_le.mp hr
  apply abs_lt.mpr
  constructor <;> linarith

/-- Pointwise trace adjustment with T(n,e_phi) = -j and t = N n - B e_phi. -/
theorem komar_integrand (N B ρ p P j : ℝ) :
    2 * (N * ρ + B * j - (-ρ + 2*p + P) * (-N) / 2) =
    N * (ρ + 2*p + P) + 2 * B * j := by ring

/-- Uniform finite tolerance, without having to choose a continuous branch. -/
theorem komar_bound (matter horizon adm : ℝ)
    (hm : |matter - 3/20| ≤ 1/50) (hh : |horizon - 1| ≤ 1/50)
    (hb : adm = horizon + matter) :
    0 < adm ∧ 1/10 < matter / adm := by
  obtain ⟨hm₁,hm₂⟩ := abs_le.mp hm
  obtain ⟨hh₁,hh₂⟩ := abs_le.mp hh
  have ha : 0 < adm := by linarith
  exact ⟨ha, (lt_div_iff₀ ha).2 (by linarith)⟩

open Filter Topology

theorem limiting_fraction {ι : Type*} {l : Filter ι} {m h : ι → ℝ}
    (hm : Tendsto m l (𝓝 (3/20))) (hh : Tendsto h l (𝓝 1)) :
    Tendsto (fun i => m i / (h i + m i)) l (𝓝 (3/23)) ∧
    ∀ᶠ i in l, 1/10 < m i / (h i + m i) := by
  have ht : Tendsto (fun i => m i / (h i + m i)) l (𝓝 (3/23)) := by
    rw [show (3/23 : ℝ) = 3/20 / (1 + 3/20) by norm_num]
    exact hm.div (hh.add hm) (by norm_num)
  exact ⟨ht, ht.eventually (lt_mem_nhds (by norm_num))⟩

#print axioms inner_gap
#print axioms outer_gap
#print axioms phase_room
#print axioms select_scales
#print axioms shell_invariance
#print axioms komar_integrand
#print axioms komar_bound
#print axioms limiting_fraction

end PC2457

namespace PC2457
open MeasureTheory

/-- Data at one point of an annulus. B is W times the axial radius,
S the spatial stress trace, and D the volume density relative to
Euclidean coordinates. -/
structure LocalData where
  ρ : ℝ
  S : ℝ
  j : ℝ
  B : ℝ
  N : ℝ
  D : ℝ

def LocalData.density (p : LocalData) : ℝ :=
  p.D * (p.N * (p.ρ + p.S) + 2 * p.B * p.j)

def LocalData.controlled (p : LocalData) : Prop :=
  0 ≤ p.ρ ∧ 0 ≤ p.S ∧ p.S ≤ p.ρ / 100 ∧ |p.j| ≤ p.ρ ∧
  |p.B| ≤ 1/100 ∧ |p.N - 1| ≤ 1/100 ∧ |p.D - 1| ≤ 1/100

theorem density_comparison {p : LocalData} (hp : p.controlled) :
    (9/10) * p.ρ ≤ p.density ∧ p.density ≤ (11/10) * p.ρ := by
  rcases hp with ⟨hr, hs, hs', hj, hb, hn, hd⟩
  obtain ⟨hn₁, hn₂⟩ := abs_le.mp hn
  obtain ⟨hd₁, hd₂⟩ := abs_le.mp hd
  have hBj : |p.B * p.j| ≤ (1/100) * p.ρ := by
    rw [abs_mul]
    exact mul_le_mul hb hj (abs_nonneg _) (by norm_num)
  obtain ⟨hb₁, hb₂⟩ := abs_le.mp hBj
  have hlow : (97/100) * p.ρ ≤ p.N * (p.ρ + p.S) + 2 * p.B * p.j := by
    have h := mul_le_mul (show (99/100) ≤ p.N by linarith)
      (show p.ρ ≤ p.ρ + p.S by linarith) hr (show 0 ≤ p.N by linarith)
    linarith
  have hhigh : p.N * (p.ρ + p.S) + 2 * p.B * p.j ≤ (105/100) * p.ρ := by
    have h := mul_le_mul (show p.N ≤ 101/100 by linarith)
      (show p.ρ + p.S ≤ (101/100) * p.ρ by linarith)
      (show 0 ≤ p.ρ + p.S by linarith) (by norm_num)
    linarith
  have hlo := mul_le_mul (show (99/100) ≤ p.D by linarith) hlow
    (by positivity) (show 0 ≤ p.D by linarith)
  have hhi := mul_le_mul (show p.D ≤ 101/100 by linarith) hhigh
    (by linarith) (by norm_num)
  unfold LocalData.density
  constructor <;> linarith

/-- Apply on the union of the matter annuli with Euclidean measure.
All smallness assumptions are on fields, with no assumed bound on
the integrated Komar contribution. -/
theorem integrated_benchmark {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (f : X → LocalData) (hc : ∀ x, (f x).controlled)
    (hr : Integrable (fun x => (f x).ρ) μ)
    (hd : Integrable (fun x => (f x).density) μ)
    (hn : (∫ x, (f x).ρ ∂μ) = 3 / 20)
    (H M : ℝ) (hh : |H - 1| ≤ 1 / 50)
    (hb : M = H + ∫ x, (f x).density ∂μ) :
    0 < M ∧ 1/10 < (∫ x, (f x).density ∂μ) / M := by
  have hlo := integral_mono (hr.const_mul (9/10 : ℝ)) hd
    (fun x => (density_comparison (hc x)).1)
  have hhi := integral_mono hd (hr.const_mul (11/10 : ℝ))
    (fun x => (density_comparison (hc x)).2)
  rw [integral_const_mul, hn] at hlo hhi
  apply komar_bound _ H M _ hh hb
  apply abs_le.mpr
  constructor <;> linarith

#print axioms density_comparison
#print axioms integrated_benchmark
end PC2457
