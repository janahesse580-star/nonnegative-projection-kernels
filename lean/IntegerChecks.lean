/- Standalone finite checks for Part I, Appendix A.
No external imports. All reductions go through the Lean kernel.
See README.md for the analytic steps required in addition to these reductions. -/
namespace KernelBounds
set_option maxRecDepth 8192
set_option maxHeartbeats 2000000

def S : Nat := 2^192

def fac : Nat → Nat
  | 0 => 1
  | n+1 => (n+1) * fac n

theorem expRemainder : 9^111 * S < fac 111 := by decide +kernel
theorem logRemainder : 3 * S < 3^221 := by decide +kernel

/-- Nonnegative endpoints in units of 1/S. -/
structure Box where
  lo : Nat
  hi : Nat

def up (m d : Nat) := (m + d - 1) / d
def pt (n : Nat) : Box := ⟨n*S,n*S⟩
def rat (m d : Nat) : Box := ⟨m*S/d, up (m*S) d⟩
def add (x y : Box) : Box := ⟨x.lo+y.lo,x.hi+y.hi⟩
def sub (x y : Box) : Box := ⟨x.lo-y.hi,x.hi-y.lo⟩
def mul (x y : Box) : Box := ⟨x.lo*y.lo/S,up (x.hi*y.hi) S⟩
def times (m : Nat) (x : Box) : Box := ⟨m*x.lo,m*x.hi⟩
def over (x : Box) (d : Nat) : Box := ⟨x.lo/d,up x.hi d⟩
def quot (x y : Box) : Box := ⟨x.lo*S/y.hi,up (x.hi*S) y.lo⟩
def widen (x : Box) : Box := ⟨x.lo-1,x.hi+1⟩

def atTerm (k j : Nat) := rat 1 ((2*j+1)*k^(2*j+1))

def atPairs (k : Nat) : Nat → Box
  | 0 => pt 0
  | n+1 => add (atPairs k n) (sub (atTerm k (2*n)) (atTerm k (2*n+1)))

def invTan (k : Nat) : Box :=
  let b := atPairs k 24
  ⟨b.lo, b.hi + (atTerm k 48).hi⟩

def machin : Box := sub (times 16 (invTan 5)) (times 4 (invTan 239))

def v0 : Nat := 3541475413974709703273389714898257109086868473468680041751
def invRoot : Box := ⟨v0-1024, v0+1024⟩

theorem rootLower : invRoot.lo^2 * machin.hi < S^3 := by decide +kernel
theorem rootUpper : S^3 < invRoot.hi^2 * machin.lo := by decide +kernel

/- Sum positive and negative terms separately. Avoid subtraction of
   nearly equal large numbers until the final subtraction in each series. -/
structure Acc where
  term : Box
  ePos : Box
  eNeg : Box
  fPos : Box
  fNeg : Box

def series (w : Box) : Nat → Acc
  | 0 => ⟨pt 1,pt 1,pt 0,pt 1,pt 0⟩
  | n+1 =>
    let a := series w n
    let t := over (mul a.term w) (n+1)
    let h := over t (2*n+3)
    if n%2 = 0 then ⟨t,a.ePos,add a.eNeg t,a.fPos,add a.fNeg h⟩
    else ⟨t,add a.ePos t,a.eNeg,add a.fPos h,a.fNeg⟩

def polyLog (y : Box) : Nat → Box
  | 0 => pt 0
  | n+1 => add (rat 1 (2*(109-n)+1)) (mul y (polyLog y n))

def minusLog (a : Box) : Box :=
  let t := quot (sub (pt 1) a) (add (pt 1) a)
  widen (times 2 (mul t (polyLog (mul t t) 110)))

structure Point where
  cdf : Box
  l : Box
  b : Box
  v : Box
  r : Box
  plus : Box
  minus : Box
  value : Box

def evaluate (z : Box) : Point :=
  let a := series (mul z z) 110
  let e := widen (sub a.ePos a.eNeg)
  let g := widen (sub a.fPos a.fNeg)
  let A := add (rat 1 2) (mul z (mul invRoot g))
  let l := quot (mul invRoot e) A
  let b := add z (over l 2)
  let v := sub (pt 1) (mul l b)
  let l2 := mul l l
  let r := sub (times 4 (minusLog A)) l2
  let l3 := mul l2 l
  let pos := times 2 (add (mul l (mul r v)) (mul l3 v))
  let neg := add (mul b (mul r r)) (times 4 (mul l3 (mul b b)))
  let u := quot r (times 4 l)
  ⟨A,l,b,v,r,pos,neg,add (over v 2) (mul u u)⟩

def z0 : Nat := 199349599757176925657596787449
def a : Box := rat z0 (10^29)
def b : Box := rat (z0+1) (10^29)
def L : Point := evaluate a
def R : Point := evaluate b
def B : Point := evaluate ⟨a.lo,b.hi⟩

theorem leftSign : L.plus.hi < L.minus.lo := by decide +kernel
theorem rightSign : R.minus.hi < R.plus.lo := by decide +kernel

def l0 : Nat := 1063099618631629487216963
def c0 : Nat := 53956232851052091025213391

theorem tiltBin :
    l0*S < B.l.lo * 10^26 ∧ B.l.hi * 10^26 < (l0+1)*S := by decide +kernel
/-- One box for the entire z bracket fails the requested value precision. -/
theorem coarseFails :
    ¬ (c0*S < B.value.lo * 10^26 ∧ B.value.hi * 10^26 < (c0+1)*S) := by
  decide +kernel

def node (i : Nat) := rat (16*z0+i) (16*10^29)
def cell (i : Nat) : Box := ⟨(node i).lo,(node (i+1)).hi⟩

def ok (i : Nat) : Bool :=
  let p := evaluate (cell i)
  decide (p.cdf.lo > S/2 ∧ p.cdf.hi < S ∧ 0 < p.l.lo ∧ 0 < p.v.lo ∧
          0 < p.r.lo ∧ c0*S < p.value.lo*10^26 ∧ p.value.hi*10^26 < (c0+1)*S)

theorem endpoints : (cell 0).lo = a.lo ∧ (cell 15).hi = b.hi := by decide +kernel

theorem coverCheck :
    ((List.range 16).all fun i => decide
        ((cell i).lo < (cell i).hi ∧ (cell i).hi ≥ (node (i+1)).lo)) = true := by
  decide +kernel

theorem valueBin : (List.range 16).all ok = true := by decide +kernel

#print axioms expRemainder
#print axioms logRemainder
#print axioms rootLower
#print axioms rootUpper
#print axioms leftSign
#print axioms rightSign
#print axioms tiltBin
#print axioms coarseFails
#print axioms endpoints
#print axioms coverCheck
#print axioms valueBin

/- The following list data encode the rational partition in
   results/curvature-cover.tsv in units of 1/1638400. In each block
   the starting point is explicit and the list contains right endpoints.
   The polynomial evaluations are recomputed, without stored margins. -/

def hull (x y : Box) : Box := ⟨min x.lo y.lo, max x.hi y.hi⟩
def square (x : Box) := mul x x
def grid : Nat := 1638400

inductive Test where
  | neg | rise | pos

def onBox (test : Test) (i j : Nat) : Bool :=
  let left := evaluate (rat i grid)
  let right := evaluate (rat j grid)
  let l := hull left.l right.l
  let b' := hull left.b right.b
  let T := hull (minusLog left.cdf) (minusLog right.cdf)
  let v := sub (pt 1) (mul l b')
  let u := sub (quot T l) (over l 4)
  let q := quot v (times 2 b')
  let p := sub (times 2 u) q
  let bs := square b'
  let top := quot (pt 1) (times 4 bs)
  let bot := add (add (over (square l) 4) (mul l b')) (square p)
  decide (0 < l.lo ∧ 0 < b'.lo ∧ 0 < v.lo ∧ 0 < u.lo ∧ 0 < p.lo ∧
          S/2 ≤ left.cdf.lo ∧ left.cdf.hi < S ∧
          S/2 ≤ right.cdf.lo ∧ right.cdf.hi < S) &&
  match test with
  | .neg => decide (top.hi < bot.lo)
  | .pos => decide (bot.hi < top.lo)
  | .rise =>
    let lb := mul l b'
    let dp := sub (add (times 4 (mul b' (sub q u))) lb) (quot v (times 2 bs))
    let good := add (add (mul l lb) (times 2 (mul b' lb))) (times 2 (mul p dp))
    let bad := add (quot v (times 2 (mul b' bs))) (mul l v)
    decide (u.hi < q.lo ∧ 0 < dp.lo ∧ bad.hi < good.lo)

def walk (test : Test) (stop : Nat) : Nat → List Nat → Bool
  | x, [] => x == stop
  | x, y::ys => decide (x < y) && onBox test x y && walk test stop y ys

theorem gridBoundaries : 3260416 * 100 = 199 * grid ∧
    3276800 = 2 * grid ∧ 4915200 = 3 * grid := by decide +kernel

#print axioms gridBoundaries

def neg1 : Bool := walk .neg 2419840 0
  [101888, 203776, 305664, 407552, 509440, 611328, 713216, 815104,
   916992, 1018880, 1120768, 1222656, 1324544, 1426432, 1528320, 1630208,
   1681152, 1732096, 1783040, 1833984, 1884928, 1935872, 1986816, 2037760,
   2088704, 2139648, 2190592, 2241536, 2292480, 2343424, 2394368, 2419840]

theorem neg1Verified : neg1 = true := by decide +kernel

def neg2 : Bool := walk .neg 2999328 2419840
  [2445312, 2470784, 2496256, 2521728, 2547200, 2572672, 2598144, 2623616,
   2649088, 2674560, 2700032, 2725504, 2750976, 2776448, 2789184, 2801920,
   2814656, 2827392, 2840128, 2852864, 2865600, 2878336, 2891072, 2903808,
   2916544, 2929280, 2942016, 2954752, 2967488, 2980224, 2992960, 2999328]

theorem neg2Verified : neg2 = true := by decide +kernel

def neg3 : Bool := walk .neg 3158528 2999328
  [3005696, 3012064, 3018432, 3024800, 3031168, 3037536, 3043904, 3050272,
   3056640, 3063008, 3069376, 3075744, 3082112, 3088480, 3094848, 3101216,
   3107584, 3113952, 3117136, 3120320, 3123504, 3126688, 3129872, 3133056,
   3136240, 3139424, 3142608, 3145792, 3148976, 3152160, 3155344, 3158528]

theorem neg3Verified : neg3 = true := by decide +kernel

def neg4 : Bool := walk .neg 3223800 3158528
  [3161712, 3164896, 3168080, 3171264, 3174448, 3177632, 3180816, 3184000,
   3187184, 3188776, 3190368, 3191960, 3193552, 3195144, 3196736, 3198328,
   3199920, 3201512, 3203104, 3204696, 3206288, 3207880, 3209472, 3211064,
   3212656, 3214248, 3215840, 3217432, 3219024, 3220616, 3222208, 3223800]

theorem neg4Verified : neg4 = true := by decide +kernel

def neg5 : Bool := walk .neg 3247680 3223800
  [3225392, 3226188, 3226984, 3227780, 3228576, 3229372, 3230168, 3230964,
   3231760, 3232556, 3233352, 3234148, 3234944, 3235740, 3236536, 3237332,
   3238128, 3238924, 3239720, 3240516, 3241312, 3242108, 3242904, 3243700,
   3244496, 3245292, 3245690, 3246088, 3246486, 3246884, 3247282, 3247680]

theorem neg5Verified : neg5 = true := by decide +kernel

def neg6 : Bool := walk .neg 3258028 3247680
  [3248078, 3248476, 3248874, 3249272, 3249670, 3250068, 3250466, 3250864,
   3251262, 3251660, 3252058, 3252456, 3252854, 3253252, 3253650, 3254048,
   3254446, 3254844, 3255242, 3255640, 3255839, 3256038, 3256237, 3256436,
   3256635, 3256834, 3257033, 3257232, 3257431, 3257630, 3257829, 3258028]

theorem neg6Verified : neg6 = true := by decide +kernel

def neg7 : Bool := walk .neg 3260416 3258028
  [3258227, 3258426, 3258625, 3258824, 3259023, 3259222, 3259421, 3259620,
   3259819, 3260018, 3260217, 3260416]

theorem neg7Verified : neg7 = true := by decide +kernel

def rise1 : Bool := walk .rise 3276800 3260416
  [3268608, 3276800]

theorem rise1Verified : rise1 = true := by decide +kernel

def pos1 : Bool := walk .pos 3292000 3276800
  [3277200, 3277600, 3278000, 3278400, 3278800, 3279200, 3279600, 3280000,
   3280400, 3280800, 3281200, 3281600, 3282000, 3282400, 3282800, 3283200,
   3283600, 3284000, 3284400, 3284800, 3285200, 3285600, 3286000, 3286400,
   3286800, 3287200, 3288000, 3288800, 3289600, 3290400, 3291200, 3292000]

theorem pos1Verified : pos1 = true := by decide +kernel

def pos2 : Bool := walk .pos 3324800 3292000
  [3292800, 3293600, 3294400, 3295200, 3296000, 3296800, 3297600, 3298400,
   3299200, 3300000, 3300800, 3301600, 3302400, 3303200, 3304000, 3304800,
   3305600, 3306400, 3307200, 3308000, 3308800, 3309600, 3310400, 3312000,
   3313600, 3315200, 3316800, 3318400, 3320000, 3321600, 3323200, 3324800]

theorem pos2Verified : pos2 = true := by decide +kernel

def pos3 : Bool := walk .pos 3395200 3324800
  [3326400, 3328000, 3329600, 3331200, 3332800, 3334400, 3336000, 3337600,
   3339200, 3340800, 3342400, 3344000, 3345600, 3347200, 3348800, 3350400,
   3352000, 3353600, 3355200, 3356800, 3360000, 3363200, 3366400, 3369600,
   3372800, 3376000, 3379200, 3382400, 3385600, 3388800, 3392000, 3395200]

theorem pos3Verified : pos3 = true := by decide +kernel

def pos4 : Bool := walk .pos 3526400 3395200
  [3398400, 3401600, 3404800, 3408000, 3411200, 3414400, 3417600, 3420800,
   3424000, 3427200, 3430400, 3433600, 3436800, 3440000, 3443200, 3446400,
   3449600, 3452800, 3456000, 3459200, 3462400, 3465600, 3468800, 3475200,
   3481600, 3488000, 3494400, 3500800, 3507200, 3513600, 3520000, 3526400]

theorem pos4Verified : pos4 = true := by decide +kernel

def pos5 : Bool := walk .pos 3731200 3526400
  [3532800, 3539200, 3545600, 3552000, 3558400, 3564800, 3571200, 3577600,
   3584000, 3590400, 3596800, 3603200, 3609600, 3616000, 3622400, 3628800,
   3635200, 3641600, 3648000, 3654400, 3660800, 3667200, 3673600, 3680000,
   3686400, 3692800, 3699200, 3705600, 3712000, 3718400, 3724800, 3731200]

theorem pos5Verified : pos5 = true := by decide +kernel

def pos6 : Bool := walk .pos 3968000 3731200
  [3737600, 3744000, 3750400, 3756800, 3763200, 3769600, 3776000, 3782400,
   3788800, 3795200, 3801600, 3808000, 3814400, 3820800, 3827200, 3833600,
   3840000, 3846400, 3852800, 3859200, 3865600, 3872000, 3878400, 3884800,
   3891200, 3897600, 3904000, 3916800, 3929600, 3942400, 3955200, 3968000]

theorem pos6Verified : pos6 = true := by decide +kernel

def pos7 : Bool := walk .pos 4377600 3968000
  [3980800, 3993600, 4006400, 4019200, 4032000, 4044800, 4057600, 4070400,
   4083200, 4096000, 4108800, 4121600, 4134400, 4147200, 4160000, 4172800,
   4185600, 4198400, 4211200, 4224000, 4236800, 4249600, 4262400, 4275200,
   4288000, 4300800, 4313600, 4326400, 4339200, 4352000, 4364800, 4377600]

theorem pos7Verified : pos7 = true := by decide +kernel

def pos8 : Bool := walk .pos 4678400 4377600
  [4390400, 4403200, 4416000, 4428800, 4441600, 4454400, 4467200, 4480000,
   4492800, 4505600, 4518400, 4531200, 4544000, 4556800, 4569600, 4576000,
   4582400, 4588800, 4595200, 4601600, 4608000, 4614400, 4620800, 4627200,
   4633600, 4640000, 4646400, 4652800, 4659200, 4665600, 4672000, 4678400]

theorem pos8Verified : pos8 = true := by decide +kernel

def pos9 : Bool := walk .pos 4883200 4678400
  [4684800, 4691200, 4697600, 4704000, 4710400, 4716800, 4723200, 4729600,
   4736000, 4742400, 4748800, 4755200, 4761600, 4768000, 4774400, 4780800,
   4787200, 4793600, 4800000, 4806400, 4812800, 4819200, 4825600, 4832000,
   4838400, 4844800, 4851200, 4857600, 4864000, 4870400, 4876800, 4883200]

theorem pos9Verified : pos9 = true := by decide +kernel

def pos10 : Bool := walk .pos 4915200 4883200
  [4889600, 4896000, 4902400, 4908800, 4915200]

theorem pos10Verified : pos10 = true := by decide +kernel

theorem allBlocks :
    neg1 = true ∧
    neg2 = true ∧
    neg3 = true ∧
    neg4 = true ∧
    neg5 = true ∧
    neg6 = true ∧
    neg7 = true ∧
    rise1 = true ∧
    pos1 = true ∧
    pos2 = true ∧
    pos3 = true ∧
    pos4 = true ∧
    pos5 = true ∧
    pos6 = true ∧
    pos7 = true ∧
    pos8 = true ∧
    pos9 = true ∧
    pos10 = true := by
  exact ⟨neg1Verified,
         neg2Verified,
         neg3Verified,
         neg4Verified,
         neg5Verified,
         neg6Verified,
         neg7Verified,
         rise1Verified,
         pos1Verified,
         pos2Verified,
         pos3Verified,
         pos4Verified,
         pos5Verified,
         pos6Verified,
         pos7Verified,
         pos8Verified,
         pos9Verified,
         pos10Verified⟩

#print axioms allBlocks

/-- Coverage in any linearly ordered ambient space, represented by
    a left and a right predicate on the grid. For a real point t take
    P i to mean i/grid ≤ t and Q i to mean t ≤ i/grid. -/
def Covers (test : Test) (lo hi : Nat) : Prop :=
  ∀ P Q : Nat → Prop, (∀ j, Q j ∨ P j) → P lo → Q hi →
  ∃ i j : Nat, lo ≤ i ∧ i < j ∧ j ≤ hi ∧ P i ∧ Q j ∧ onBox test i j = true

theorem extractAnd {a b : Bool} (h : (a && b) = true) : a = true ∧ b = true := by
  cases a with
  | false => contradiction
  | true => exact ⟨rfl,h⟩

theorem ordered {test : Test} {hi lo : Nat} {xs : List Nat}
    (h : walk test hi lo xs = true) : lo ≤ hi := by
  induction xs generalizing lo with
  | nil =>
    have e : lo = hi := Nat.eq_of_beq_eq_true h
    exact Nat.le_of_eq e
  | cons y ys ih =>
    have h1 := extractAnd h
    have h2 := extractAnd h1.left
    exact Nat.le_trans (Nat.le_of_lt (of_decide_eq_true h2.left)) (ih h1.right)

theorem coversOfWalk {test : Test} {hi lo : Nat} {xs : List Nat}
    (h : walk test hi lo xs = true) (hne : lo < hi) : Covers test lo hi := by
  induction xs generalizing lo with
  | nil =>
    have e : lo = hi := Nat.eq_of_beq_eq_true h
    exact False.elim ((Nat.ne_of_lt hne) e)
  | cons y ys ih =>
    have h1 := extractAnd h
    have h2 := extractAnd h1.left
    have hl : lo < y := of_decide_eq_true h2.left
    have hu : y ≤ hi := ordered h1.right
    intro P Q total hP hQ
    have here (hq : Q y) :
        ∃ i j : Nat, lo ≤ i ∧ i < j ∧ j ≤ hi ∧ P i ∧ Q j ∧ onBox test i j = true :=
      ⟨lo,y,Nat.le_refl lo,hl,hu,hP,hq,h2.right⟩
    cases Nat.decEq y hi with
    | isTrue e => exact here (e.symm ▸ hQ)
    | isFalse e => cases total y with
      | inl a => exact here a
      | inr b =>
        obtain ⟨i,j,yi,ij,jh,pi,qj,g⟩ :=
          ih h1.right (Nat.lt_of_le_of_ne hu e) P Q total b hQ
        exact ⟨i,j,Nat.le_trans (Nat.le_of_lt hl) yi,ij,jh,pi,qj,g⟩

theorem join {test : Test} {lo mid hi : Nat} (h : Covers test lo mid)
    (k : Covers test mid hi) (a : lo ≤ mid) (b : mid ≤ hi) : Covers test lo hi := by
  intro P Q total hP hQ
  cases total mid with
  | inl hm =>
    obtain ⟨i,j,li,ij,jm,pi,qj,g⟩ := h P Q total hP hm
    exact ⟨i,j,li,ij,Nat.le_trans jm b,pi,qj,g⟩
  | inr hm =>
    obtain ⟨i,j,mi,ij,jh,pi,qj,g⟩ := k P Q total hm hQ
    exact ⟨i,j,Nat.le_trans a mi,ij,jh,pi,qj,g⟩


/-- The three blocks cover the full grid including common endpoints. -/
theorem fullCover :
    Covers .neg 0 3260416 ∧ Covers .rise 3260416 3276800 ∧
    Covers .pos 3276800 4915200 := by
  have h_neg1 : Covers .neg 0 2419840 :=
    coversOfWalk neg1Verified (by decide +kernel)
  have h_neg2 : Covers .neg 2419840 2999328 :=
    coversOfWalk neg2Verified (by decide +kernel)
  have j_neg2 := join h_neg1 h_neg2 (by decide +kernel) (by decide +kernel)
  have h_neg3 : Covers .neg 2999328 3158528 :=
    coversOfWalk neg3Verified (by decide +kernel)
  have j_neg3 := join j_neg2 h_neg3 (by decide +kernel) (by decide +kernel)
  have h_neg4 : Covers .neg 3158528 3223800 :=
    coversOfWalk neg4Verified (by decide +kernel)
  have j_neg4 := join j_neg3 h_neg4 (by decide +kernel) (by decide +kernel)
  have h_neg5 : Covers .neg 3223800 3247680 :=
    coversOfWalk neg5Verified (by decide +kernel)
  have j_neg5 := join j_neg4 h_neg5 (by decide +kernel) (by decide +kernel)
  have h_neg6 : Covers .neg 3247680 3258028 :=
    coversOfWalk neg6Verified (by decide +kernel)
  have j_neg6 := join j_neg5 h_neg6 (by decide +kernel) (by decide +kernel)
  have h_neg7 : Covers .neg 3258028 3260416 :=
    coversOfWalk neg7Verified (by decide +kernel)
  have j_neg7 := join j_neg6 h_neg7 (by decide +kernel) (by decide +kernel)
  have h_rise1 : Covers .rise 3260416 3276800 :=
    coversOfWalk rise1Verified (by decide +kernel)
  have h_pos1 : Covers .pos 3276800 3292000 :=
    coversOfWalk pos1Verified (by decide +kernel)
  have h_pos2 : Covers .pos 3292000 3324800 :=
    coversOfWalk pos2Verified (by decide +kernel)
  have j_pos2 := join h_pos1 h_pos2 (by decide +kernel) (by decide +kernel)
  have h_pos3 : Covers .pos 3324800 3395200 :=
    coversOfWalk pos3Verified (by decide +kernel)
  have j_pos3 := join j_pos2 h_pos3 (by decide +kernel) (by decide +kernel)
  have h_pos4 : Covers .pos 3395200 3526400 :=
    coversOfWalk pos4Verified (by decide +kernel)
  have j_pos4 := join j_pos3 h_pos4 (by decide +kernel) (by decide +kernel)
  have h_pos5 : Covers .pos 3526400 3731200 :=
    coversOfWalk pos5Verified (by decide +kernel)
  have j_pos5 := join j_pos4 h_pos5 (by decide +kernel) (by decide +kernel)
  have h_pos6 : Covers .pos 3731200 3968000 :=
    coversOfWalk pos6Verified (by decide +kernel)
  have j_pos6 := join j_pos5 h_pos6 (by decide +kernel) (by decide +kernel)
  have h_pos7 : Covers .pos 3968000 4377600 :=
    coversOfWalk pos7Verified (by decide +kernel)
  have j_pos7 := join j_pos6 h_pos7 (by decide +kernel) (by decide +kernel)
  have h_pos8 : Covers .pos 4377600 4678400 :=
    coversOfWalk pos8Verified (by decide +kernel)
  have j_pos8 := join j_pos7 h_pos8 (by decide +kernel) (by decide +kernel)
  have h_pos9 : Covers .pos 4678400 4883200 :=
    coversOfWalk pos9Verified (by decide +kernel)
  have j_pos9 := join j_pos8 h_pos9 (by decide +kernel) (by decide +kernel)
  have h_pos10 : Covers .pos 4883200 4915200 :=
    coversOfWalk pos10Verified (by decide +kernel)
  have j_pos10 := join j_pos9 h_pos10 (by decide +kernel) (by decide +kernel)
  exact ⟨j_neg7, h_rise1, j_pos10⟩

#print axioms fullCover

end KernelBounds
