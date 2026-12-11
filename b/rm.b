; rm: the proofs' identities, checked in B with whole numbers alone.
;
; Each identity is built here from the conjecture's own polynomials (rmdata.b: a(n), b(n), r(n), c(n), H(m), R(k)) and
; read at 60 whole numbers. Cleared of denominators, every identity below is a polynomial with whole coefficients of
; degree at most 59, so if it is zero at 60 whole numbers it is zero. The readings are taken under six primes just
; below 2^31 (found here by trial division): a false identity would need every coefficient divisible by their
; product (about 2^186), far above any coefficient these polynomials can make.
whole PC u64        ; coefficients (signed), PO offsets, PD degrees
whole PO u64
whole PD u64
whole MX u64        ; mixed zeta: d, a, c, cs, HN, HD
whole MA u64        ; alpha_j = MA/MD; the site's beta_j = MB/ME; beta_0 = MB0/ME0
whole MD u64
whole MB u64
whole ME u64
whole MB0 u64
whole ME0 u64
whole RW u64        ; pi^2 rows: row, a, b, P, Q, An, Ad, RN, RM, x, t1, t0, td
whole PR u64        ; the primes
whole LK u64        ; links: i, j, U entries (4), det, a_i, b_i, a_j, b_j, value_i (p1 p0 q1 q0), value_j, symbol
use "rmdata.b"

act modc {  ; mr := c under p (c signed)
  shares c mr p
  when c >= 0x8000000000000000 { t = (0 - c) % p  mr = (p - t) % p } else { mr = c % p }
}
act pev {  ; pv := polynomial pid at px, under p (px a whole number, may be signed)
  shares c mr p pid pv px
  local j o x
  c = px  do modc  x = mr
  o = PO[pid]
  pv = 0
  j = PD[pid]
  walk {
    c = PC[o + j]  do modc
    pv = (pv * x + mr) % p
    close when j == 0
    j -= 1
  }
}
act sm {  ; mr := signed whole sv under p
  shares c mr p sv
  c = sv  do modc
}
act ipow {  ; pr := pb^pe under p
  shares p pb pe pr
  local e x
  pr = 1  x = pb % p  e = pe
  walk { close when e == 0  when e % 2 == 1 { pr = pr * x % p }  x = x * x % p  e = e / 2 }
}
act inv {  ; pr := 1/pb under p
  shares p pb pe pr
  pe = p - 2  do ipow
}
act primes {  ; PR: the six largest primes below 2^31
  local q d isp np
  make PR 6
  np = 0
  q = 2147483647
  walk {
    close when np == 6
    isp = 1
    d = 2
    walk { close when d * d > q  when q % d == 0 { isp = 0  close }  d += 1 }
    when isp == 1 { PR[np] = q  np += 1 }
    q -= 2
  }
}

act report {  ; one identity's verdict
  shares fails skips
  when fails == 0 { say "holds" } else { say "FAILS at ", fails, " readings" }
  when skips > 0 { say " (", skips, " readings skipped: a denominator vanished)" }
  say "\n"
}

; ---- 1/(1 - log 2) ----
act chklog {
  shares LA LB LR c fails mr p pid pv px skips
  local ip x ar1 rn rn1 a0 an bn r0 lhs rhs
  ; r(n+1) r(n) = a(n+1) r(n) + b(n+1);  r(0) = a(0);  T_k/T_{k-1} = k/(2(k+2)) = -b(k)/(r(k) r(k-1))
  fails = 0  skips = 0
  walk ip from 0 to 6 {
    p = PR[ip]
    pid = LR  px = 0  do pev  r0 = pv
    pid = LA  px = 0  do pev  a0 = pv
    when r0 != a0 { fails += 1 }
    walk x from 3 to 63 {
      pid = LR  px = x + 1  do pev  rn1 = pv
      pid = LR  px = x  do pev  rn = pv
      pid = LA  px = x + 1  do pev  an = pv
      pid = LB  px = x + 1  do pev  bn = pv
      when (rn1 * rn % p + p - an * rn % p + p - bn) % p != 0 { fails += 1 }
      ; ratio: k (r(k) r(k-1)) = 2(k+2) (-b(k))
      pid = LR  px = x  do pev  rn = pv
      pid = LR  px = x - 1  do pev  rn1 = pv
      pid = LB  px = x  do pev  bn = pv
      lhs = x % p * (rn * rn1 % p) % p
      rhs = 2 * (x + 2) % p * ((p - bn) % p) % p
      when lhs != rhs { fails += 1 }
    }
  }
  say "1/(1 - log 2): r(n) = 2(n+1)(n+2) carries the recurrence, starts at a(0), and gives T_k = 1/(2^(k+1)(k+1)(k+2)): "
  do report
}

; ---- the five mixed-zeta fractions ----
act chkmix {
  shares nmix c fails mr p pb pe pid pr pv px skips sv
  local i ip x d ai ci cs hn hd lhs rhs t1 t2 t3 num den j mj am ad
  walk i from 0 to nmix {
    d = MX[20 * i]  ai = MX[20 * i + 1]  ci = MX[20 * i + 2]  cs = MX[20 * i + 3]  hn = MX[20 * i + 4]  hd = MX[20 * i + 5]
    fails = 0  skips = 0
    walk ip from 0 to 6 {
      p = PR[ip]
      ; c(0) = 1: Cn(0) = cs
      pid = ci  px = 0  do pev
      when pv != cs % p { fails += 1 }
      walk x from 3 to 63 {
        ; (x+2)^d Cn(x+2) - a(x+1) Cn(x+1) + (x+1)^d Cn(x) = 0
        pb = x + 2  pe = d  do ipow  t1 = pr
        pid = ci  px = x + 2  do pev  t1 = t1 * pv % p
        pid = ai  px = x + 1  do pev  t2 = pv
        pid = ci  px = x + 1  do pev  t2 = t2 * pv % p
        pb = x + 1  pe = d  do ipow  t3 = pr
        pid = ci  px = x  do pev  t3 = t3 * pv % p
        when (t1 + p - t2 + t3) % p != 0 { fails += 1 }
        ; cs^2/(x^d Cn(x-1) Cn(x)) = sum_j alpha_j/x^j + H(x) - H(x+1),  H = HN/HD
        pb = x  pe = d  do ipow  den = pr
        pid = ci  px = x - 1  do pev  den = den * pv % p
        pid = ci  px = x  do pev  den = den * pv % p
        when den == 0 { skips += 1 } else {
          pb = den  do inv  lhs = cs * cs % p * pr % p
          rhs = 0
          walk j from 1 to 8 {
            sv = MA[7 * i + j - 1]  do sm  am = mr
            ad = MD[7 * i + j - 1]
            when am != 0 {
              pb = x  pe = j  do ipow  mj = pr * (ad % p) % p
              pb = mj  do inv
              rhs = (rhs + am * pr) % p
            }
          }
          pid = hn  px = x  do pev  num = pv
          pid = hd  px = x  do pev  pb = pv  do inv
          rhs = (rhs + num * pr) % p
          pid = hn  px = x + 1  do pev  num = pv
          pid = hd  px = x + 1  do pev  pb = pv  do inv
          rhs = (rhs + p - num * pr % p) % p
          when lhs != rhs { fails += 1 }
        }
      }
      ; the value: alpha_j = the site's beta_j, and H(1) = beta_0
      walk j from 1 to 8 {
        sv = MA[7 * i + j - 1]  do sm  t1 = mr * (ME[7 * i + j - 1] % p) % p
        sv = MB[7 * i + j - 1]  do sm  t2 = mr * (MD[7 * i + j - 1] % p) % p
        when t1 != t2 { fails += 1 }
      }
      pid = hn  px = 1  do pev  num = pv
      pid = hd  px = 1  do pev  den = pv
      sv = MB0[i]  do sm
      when num * (ME0[i] % p) % p != mr * den % p { fails += 1 }
    }
    say "mixed zeta ", i + 1, ": c carries the recurrence, the split into zeta values and H telescopes, the value is the site's: "
    do report
  }
}

; ---- the seven pi^2 rows ----
act frac2 {  ; (fn, fd) := f(k) = A + R(k+1) u_{k+1}/u_k - R(k), as a fraction under p
  shares c fd fn k0 mr p pid pv px rA rAd rm rn rx
  local n1 d1 n2 d2 un ud
  pid = rn  px = k0 + 1  do pev  n1 = pv
  pid = rm  px = k0 + 1  do pev  d1 = pv
  pid = rn  px = k0  do pev  n2 = pv
  pid = rm  px = k0  do pev  d2 = pv
  c = k0 + 1  do modc  un = rx * mr % p * mr % p
  c = (2 * k0 + 3) * (2 * k0 + 4)  do modc  ud = mr
  ; A + n1 un/(d1 ud) - n2/d2  over the common denominator rAd d1 ud d2
  fd = rAd % p * d1 % p * ud % p * d2 % p
  c = rA  do modc
  fn = (mr * (d1 * ud % p) % p * d2 % p + rAd % p * (n1 * un % p) % p * d2 % p + p - rAd % p * (n2 * d1 % p) % p * ud % p) % p
}
act chkpi2 {
  shares nrow c fails fd fn k0 mr p pb pe pid pr pv px rA rAd rm rn rx skips sv
  local i ip x ra rb rp rq row t1 t0 td lhs rhs f1n f1d f0n f0d ur1 ur2 a0 p0 q0 pk pk1 qk qk1 bk
  walk i from 0 to nrow {
    row = RW[16 * i]  ra = RW[16 * i + 1]  rb = RW[16 * i + 2]  rp = RW[16 * i + 3]  rq = RW[16 * i + 4]
    rA = RW[16 * i + 5]  rAd = RW[16 * i + 6]  rn = RW[16 * i + 7]  rm = RW[16 * i + 8]  rx = RW[16 * i + 9]
    t1 = RW[16 * i + 10]  t0 = RW[16 * i + 11]  td = RW[16 * i + 12]
    fails = 0  skips = 0
    walk ip from 0 to 6 {
      p = PR[ip]
      ; r(0) = a(0)
      pid = rp  px = 0  do pev  p0 = pv
      pid = rq  px = 0  do pev  q0 = pv
      pid = ra  px = 0  do pev  a0 = pv
      when p0 != a0 * q0 % p { fails += 1 }
      walk x from 3 to 63 {
        ; P(x+1) P(x) - a(x+1) P(x) Q(x+1) - b(x+1) Q(x) Q(x+1) = 0
        pid = rp  px = x + 1  do pev  pk1 = pv
        pid = rp  px = x  do pev  pk = pv
        pid = rq  px = x + 1  do pev  qk1 = pv
        pid = rq  px = x  do pev  qk = pv
        pid = ra  px = x + 1  do pev  lhs = pv
        pid = rb  px = x + 1  do pev  bk = pv
        when (pk1 * pk % p + p - lhs * pk % p * qk1 % p + p - bk * qk % p * qk1 % p) % p != 0 { fails += 1 }
        ; f(x) u_{x-1}-ratio P(x) P(x-1) = f(x-1) (-b(x)) Q(x) Q(x-1),  u_x/u_{x-1} = rx x^2/((2x+1)(2x+2))
        k0 = x  do frac2  f1n = fn  f1d = fd
        k0 = x - 1  do frac2  f0n = fn  f0d = fd
        pid = rp  px = x  do pev  pk = pv
        pid = rp  px = x - 1  do pev  pk1 = pv
        pid = rq  px = x  do pev  qk = pv
        pid = rq  px = x - 1  do pev  qk1 = pv
        pid = rb  px = x  do pev  bk = pv
        ur1 = rx * x % p * x % p
        ur2 = (2 * x + 1) * (2 * x + 2) % p
        ; f1n/f1d * ur1/ur2 * pk pk1  ==  f0n/f0d * (-bk) qk qk1
        lhs = f1n * ur1 % p * (pk * pk1 % p) % p * f0d % p
        rhs = f0n * ((p - bk) % p) % p * (qk * qk1 % p) % p * f1d % p * ur2 % p
        when f1d == 0 or f0d == 0 { skips += 1 } else { when lhs != rhs { fails += 1 } }
      }
      ; start: f(0) x/2 = 1/a(0)
      k0 = 0  do frac2
      when fn * (rx % p) % p * a0 % p != 2 * fd % p { fails += 1 }
      ; value: A/s = t1/td and -R(0) x/2 = t0/td   (s = 8 for x = 2, 18 for x = 1)
      sv = rA  do sm  lhs = mr * (td % p) % p
      s = 8
      when rx == 1 { s = 18 }
      sv = t1  do sm  rhs = rAd % p * s % p * mr % p
      when lhs != rhs { fails += 1 }
      pid = rn  px = 0  do pev  lhs = (p - pv) % p * (rx % p) % p * (td % p) % p
      pid = rm  px = 0  do pev
      sv = t0  do sm  rhs = 2 * pv % p * mr % p
      when lhs != rhs { fails += 1 }
    }
    say "pi^2 row ", row, ": r carries the recurrence, T_k = f(k) u_k with the given A and R, the value is the site's: "
    do report
  }
}

; ---- the gauge links: K_i(n) U(n+1) = U(n) K_j(n), det U, and W = A_j adj U(1) A_i^-1 carrying value_i to value_j ----
act chklinks {
  shares nlink c fails mr p pid pv px skips sv
  local t ip x b0 u11 u12 u21 u22 v11 v12 v21 v22 ai bi aj bj dt e i j ai0 aj0 w11 w12 w21 w22 m11 m12 m21 m22 S pn pd qn qd nn nd tn td okv
  walk t from 0 to nlink {
    b0 = 24 * t
    i = LK[b0]  j = LK[b0 + 1]
    fails = 0  skips = 0
    walk ip from 0 to 6 {
      p = PR[ip]
      walk x from 3 to 63 {
        pid = LK[b0 + 2]  px = x  do pev  u11 = pv
        pid = LK[b0 + 3]  px = x  do pev  u12 = pv
        pid = LK[b0 + 4]  px = x  do pev  u21 = pv
        pid = LK[b0 + 5]  px = x  do pev  u22 = pv
        pid = LK[b0 + 2]  px = x + 1  do pev  v11 = pv
        pid = LK[b0 + 3]  px = x + 1  do pev  v12 = pv
        pid = LK[b0 + 4]  px = x + 1  do pev  v21 = pv
        pid = LK[b0 + 5]  px = x + 1  do pev  v22 = pv
        pid = LK[b0 + 7]  px = x  do pev  ai = pv
        pid = LK[b0 + 8]  px = x  do pev  bi = pv
        pid = LK[b0 + 9]  px = x  do pev  aj = pv
        pid = LK[b0 + 10]  px = x  do pev  bj = pv
        ; [[0,bi],[1,ai]] V  =  U [[0,bj],[1,aj]]
        when bi * v21 % p != u12 { fails += 1 }
        when bi * v22 % p != (u11 * bj + u12 * aj) % p { fails += 1 }
        when (v11 + ai * v21) % p != u22 { fails += 1 }
        when (v12 + ai * v22) % p != (u21 * bj + u22 * aj) % p { fails += 1 }
        pid = LK[b0 + 6]  px = x  do pev  dt = pv
        when (u11 * u22 % p + p - u12 * u21 % p) % p != dt { fails += 1 }
      }
      ; W = A_j adj(U(1)) A_i^-1,  A = [[1, a(0)], [0, 1]]
      pid = LK[b0 + 2]  px = 1  do pev  u11 = pv
      pid = LK[b0 + 3]  px = 1  do pev  u12 = pv
      pid = LK[b0 + 4]  px = 1  do pev  u21 = pv
      pid = LK[b0 + 5]  px = 1  do pev  u22 = pv
      pid = LK[b0 + 7]  px = 0  do pev  ai0 = pv
      pid = LK[b0 + 9]  px = 0  do pev  aj0 = pv
      ; adj U(1) = [[u22, -u12], [-u21, u11]]; times A_i^-1 = [[1, -ai0], [0, 1]]
      m11 = u22  m12 = (p - u22 * ai0 % p + p - u12) % p
      m21 = (p - u21) % p  m22 = (u21 * ai0 % p + u11) % p
      ; A_j times that
      w11 = (m11 + aj0 * m21) % p  w12 = (m12 + aj0 * m22) % p  w21 = m21  w22 = m22
      ; value_i = (p1 S + p0)/(q1 S + q0); W maps it to value_j: cross product, a quadratic in S, read at S = 0, 1, 2
      walk S from 0 to 3 {
        sv = LK[b0 + 11]  do sm  pn = mr * S % p
        sv = LK[b0 + 12]  do sm  pn = (pn + mr) % p
        sv = LK[b0 + 13]  do sm  pd = mr * S % p
        sv = LK[b0 + 14]  do sm  pd = (pd + mr) % p
        sv = LK[b0 + 15]  do sm  qn = mr * S % p
        sv = LK[b0 + 16]  do sm  qn = (qn + mr) % p
        sv = LK[b0 + 17]  do sm  qd = mr * S % p
        sv = LK[b0 + 18]  do sm  qd = (qd + mr) % p
        nn = (w11 * pn + w12 * pd) % p
        nd = (w21 * pn + w22 * pd) % p
        when (nn * qd % p + p - nd * qn % p) % p != 0 { fails += 1 }
      }
    }
    when LK[b0 + 19] == 0 { say "Catalan row ", j, " from row ", i, ": " } else { say "pi^2 row ", j, " from row ", i, ": " }
    say "the link identity, its determinant, and value ", i, " carried to value ", j, ": "
    do report
  }
}

; ---- the Catalan base certificate, divided by tau(n,k) and cleared (a polynomial in n and k), on a 30 x 30 grid ----
act chkcatbase {
  shares fails p skips
  local ip nn kk lhs d
  fails = 0  skips = 0
  walk ip from 0 to 6 {
    p = PR[ip]
    walk nn from 3 to 33 {
      walk kk from 2 to 32 {
        ; [2n(n+2k+1) - (3n^2+3n+1) - 2k(2k+n+1)](n+2k+2) + (n+1)^3 + (2k+1)^3 = 0
        d = nn + 2 * kk + 2
        lhs = (2 * nn * (nn + 2 * kk + 1) + 4 * kk * kk + 2 * kk * (nn + 1)) % p
        lhs = (lhs + p * 4 - (3 * nn * nn + 3 * nn + 1) % p - (2 * kk * (2 * kk + nn + 1)) % p - (4 * kk * kk + 2 * kk * (nn + 1)) % p) % p
        lhs = (lhs * (d % p) % p + (nn + 1) * (nn + 1) % p * (nn + 1) % p + (2 * kk + 1) * (2 * kk + 1) % p * (2 * kk + 1) % p) % p
        when lhs != 0 { fails += 1 }
      }
    }
  }
  say "Catalan base: 2n^2 tau(n-1,k) - a(n) tau(n,k) + (n+1)^2 tau(n+1,k) = H(n,k+1) - H(n,k), with H = -2k(2k+n+1) tau: "
  do report
}

; ---- fractions under p, cleared: (fn_, fd_) += (an_/ad_) ----
act fadd {
  shares fn_ fd_ an_ ad_ p
  fn_ = (fn_ * ad_ % p + an_ * fd_ % p) % p
  fd_ = fd_ * ad_ % p
}
act sg {  ; mr := signed sv under p
  shares c mr p sv
  c = sv  do modc
}
; ---- the Franel row: three certificates, divided by B(n,k) and cleared, on a 30 x 30 grid ----
act chkfranel {
  shares fails p skips fn_ fd_ an_ ad_ c mr sv
  local ip nn kk ln ld rn rd
  walk ip from 0 to 6 {
  }
  fails = 0  skips = 0
  walk ip from 0 to 6 {
    p = PR[ip]
    walk nn from 3 to 33 {
      walk kk from 2 to 32 {
        ; (i)  (n+1)^3 (2k-n)/(n+1-k)^2 - (7n^2+7n+2) - 8n (n-k)^2/(2k-n+1)
        ;      - (2k-3n-1)(2k+2)(2k+1)/(2k+1-n) + (2k-3n-3) k^2 (2k-n)/(n-k+1)^2 = 0
        fn_ = 0  fd_ = 1
        sv = (nn + 1) * (nn + 1) * (nn + 1) * (2 * kk - nn)  do sg  an_ = mr  sv = (nn + 1 - kk) * (nn + 1 - kk)  do sg  ad_ = mr  do fadd
        sv = 0 - (7 * nn * nn + 7 * nn + 2)  do sg  an_ = mr  ad_ = 1  do fadd
        sv = 0 - 8 * nn * (nn - kk) * (nn - kk)  do sg  an_ = mr  sv = 2 * kk - nn + 1  do sg  ad_ = mr  do fadd
        sv = 0 - (2 * kk - 3 * nn - 1) * (2 * kk + 2) * (2 * kk + 1)  do sg  an_ = mr  sv = 2 * kk + 1 - nn  do sg  ad_ = mr  do fadd
        sv = (2 * kk - 3 * nn - 3) * kk * kk * (2 * kk - nn)  do sg  an_ = mr  sv = (nn - kk + 1) * (nn - kk + 1)  do sg  ad_ = mr  do fadd
        when fn_ != 0 { fails += 1 }
        ; (ii) 1/(n(n-k)) + 1/(nk) + 1/k^2 - n/(k^2 (n-k)) = 0
        fn_ = 0  fd_ = 1
        an_ = 1  sv = nn * (nn - kk)  do sg  ad_ = mr  do fadd
        an_ = 1  ad_ = nn * kk % p  do fadd
        an_ = 1  ad_ = kk * kk % p  do fadd
        sv = 0 - nn  do sg  an_ = mr  sv = kk * kk * (nn - kk)  do sg  ad_ = mr  do fadd
        when fn_ != 0 { fails += 1 }
        ; (iii) T1 + T2 + T3 - Hs(k) - Hs(k-1) (k/(n-k+1)) (2k-n)(2k-n-1)/(2k(2k-1)) = 0, with
        ;   T1 = (2k-3n-3)(2k-n)/(n-k+1)^2, T2 = (n+1)(2k-n)/(n+1-k)^2, T3 = 8(n-k)/(2k-n+1),
        ;   Hs(k) = -4(4kn+2k-3n^2-n)(2k+1)/(n(n+1)(2k-n+1))
        fn_ = 0  fd_ = 1
        sv = (2 * kk - 3 * nn - 3) * (2 * kk - nn)  do sg  an_ = mr  sv = (nn - kk + 1) * (nn - kk + 1)  do sg  ad_ = mr  do fadd
        sv = (nn + 1) * (2 * kk - nn)  do sg  an_ = mr  sv = (nn + 1 - kk) * (nn + 1 - kk)  do sg  ad_ = mr  do fadd
        sv = 8 * (nn - kk)  do sg  an_ = mr  sv = 2 * kk - nn + 1  do sg  ad_ = mr  do fadd
        sv = 4 * (4 * kk * nn + 2 * kk - 3 * nn * nn - nn) * (2 * kk + 1)  do sg  an_ = mr  sv = nn * (nn + 1) * (2 * kk - nn + 1)  do sg  ad_ = mr  do fadd
        ; - Hs(k-1) * ratio:  +4(4(k-1)n+2(k-1)-3n^2-n)(2k-1) k (2k-n)(2k-n-1) / (n(n+1)(2k-n-1) (n-k+1) 2k (2k-1))
        sv = 4 * (4 * (kk - 1) * nn + 2 * (kk - 1) - 3 * nn * nn - nn) * (2 * kk - 1) * kk * (2 * kk - nn) * (2 * kk - nn - 1)  do sg  an_ = mr
        sv = nn * (nn + 1) * (2 * kk - nn - 1) * (nn - kk + 1) * 2 * kk * (2 * kk - 1)  do sg  ad_ = mr  do fadd
        when fn_ != 0 { fails += 1 }
      }
    }
  }
  say "Franel row (24/pi^2): the Franel certificate, the step of delta in k, and the companion's certificate H: "
  do report
}

do primes
say "primes: ", PR[0], " ", PR[1], " ", PR[2], " ", PR[3], " ", PR[4], " ", PR[5], "\n"
do rmload
do chklog
do chkmix
do chkpi2
do rmload2
do chklinks
do chkcatbase
do chkfranel
