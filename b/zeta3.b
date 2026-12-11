; zeta3: the two certificates for 8/(7 zeta(3)) and 12/(7 zeta(3)), checked in B with whole numbers alone.
;
; Each certificate says  L R_N(t) = G(N, t+1) - G(N, t)  with G = R_N(t) W(N, t). Divided by R_N(t) it is an identity
; between rational functions of N and t: every factor of R cancels into the ratios r1 = R_{N+1}/R_N, r2 = R_{N+2}/R_N and
; sh = R_N(t+1)/R_N(t). Cleared of denominators it is a polynomial of degree well below 30 in each of N and t, so if it is
; zero on a 30 x 30 grid it is zero. The half steps are read as t = u/2 with u whole. The readings are taken under the
; six primes just below 2^31 (found here by trial division); a grid point where a denominator vanishes is skipped.
whole PR u64

act modc {  ; mr := c under p (c signed)
  shares c mr p
  when c >= 0x8000000000000000 { t = (0 - c) % p  mr = (p - t) % p } else { mr = c % p }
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
act report {
  shares fails skips
  when fails == 0 { say "holds" } else { say "FAILS at ", fails, " readings" }
  when skips > 0 { say " (", skips, " readings skipped: a denominator vanished)" }
  say "\n"
}
act half {  ; hv := (whole sv)/2 under p
  shares c mr p sv hv h2
  c = sv  do modc  hv = mr * h2 % p
}

; ---- 8/(7 zeta(3)):  R_N(t) = prod_{j<N} (t + j/2)^2 / prod_{i<=N} (t + i)^2 ----
;   L = (N+2)^3 S_{N+2} - (2N+3)(3(N+1)^2+3(N+1)+1) S_{N+1} + (N+1)^3 S_N,   W(t) = (t - 1/2)^2 P(N,t) / (t+N+1)^2,
;   P = -7N^3 - 16N^2 t - 22N^2 - 8N t^2 - 40N t - 20N - 12t^2 - 24t - 4
act wz1 {  ; wv := W(N, tt) for the first certificate (tt given under p)
  shares p pb pe pr nn tt wv h2 skips bad
  local pp dd tm
  pp = (p - 7 * nn % p * nn % p * nn % p) % p
  pp = (pp + p - 16 * nn % p * nn % p * tt % p) % p
  pp = (pp + p - 22 * nn % p * nn % p) % p
  pp = (pp + p - 8 * nn % p * tt % p * tt % p) % p
  pp = (pp + p - 40 * nn % p * tt % p) % p
  pp = (pp + p - 20 * nn % p) % p
  pp = (pp + p - 12 * tt % p * tt % p) % p
  pp = (pp + p - 24 * tt % p) % p
  pp = (pp + p - 4) % p
  tm = (tt + p - h2) % p
  dd = (tt + nn + 1) % p  dd = dd * dd % p
  when dd == 0 { bad = 1 } else { pb = dd  do inv  wv = tm * tm % p * pp % p * pr % p }
}
act chkz1 {
  shares fails skips p pb pe pr c mr sv hv h2 nn tt wv bad
  local ip u r1 r2 sh lhs w0 w1 a b d1 d2 d3
  fails = 0  skips = 0
  walk ip from 0 to 6 {
    p = PR[ip]
    pb = 2  do inv  h2 = pr
    walk nn from 0 to 30 {
      walk u from 1 to 31 {
        bad = 0
        sv = u  do half  tt = hv
        ; r1 = (t + N/2)^2 / (t+N+1)^2 ; r2 = r1 (t + (N+1)/2)^2 / (t+N+2)^2
        sv = u + nn  do half  a = hv
        sv = u + nn + 1  do half  b = hv
        d1 = (tt + nn + 1) % p  d2 = (tt + nn + 2) % p  d3 = (tt + h2) % p
        when d1 * d2 % p * d3 % p == 0 { skips += 1 } else {
          pb = d1 * d1 % p  do inv  r1 = a * a % p * pr % p
          pb = d2 * d2 % p  do inv  r2 = r1 * (b * b % p) % p * pr % p
          ; sh = ((t+N/2)(t+(N+1)/2) / ((t+1/2)(t+N+1)))^2
          pb = d3 * d1 % p  do inv  sh = a * b % p * pr % p  sh = sh * sh % p
          lhs = (nn + 2) * (nn + 2) % p * (nn + 2) % p * r2 % p
          lhs = (lhs + p - (2 * nn + 3) % p * ((3 * (nn + 1) * (nn + 1) + 3 * (nn + 1) + 1) % p) % p * r1 % p) % p
          lhs = (lhs + (nn + 1) * (nn + 1) % p * (nn + 1) % p) % p
          do wz1  w0 = wv
          tt = (tt + 1) % p  do wz1  w1 = wv
          when bad == 1 { skips += 1 } else {
            when (lhs + p - w1 * sh % p + w0) % p != 0 { fails += 1 }
          }
        }
      }
    }
  }
  say "8/(7 zeta(3)): L R_N(t) = G(N,t+1) - G(N,t) with G = R_N (t-1/2)^2 P/(t+N+1)^2, on a 30 x 30 grid: "
  do report
}

; ---- 12/(7 zeta(3)):  R_N(t) = prod_{j<N} (t + j + 1/2) / prod_{i<=N} (t + i)^3 ----
;   L = 2(N+2)^5 S_{N+2} - (2N+3)(5N^2+15N+12) S_{N+1} + 8(N+1) S_N,   W(t) = (t - 1/2) P(N,t) / (t+N+1)^3,
;   P = -12N^3 - 26N^2 t - 36N^2 - 18N t^2 - 53N t - 33N - 4t^3 - 18t^2 - 26t - 8
act wz2 {
  shares p pb pe pr nn tt wv h2 skips bad
  local pp dd
  pp = (p - 12 * nn % p * nn % p * nn % p) % p
  pp = (pp + p - 26 * nn % p * nn % p * tt % p) % p
  pp = (pp + p - 36 * nn % p * nn % p) % p
  pp = (pp + p - 18 * nn % p * tt % p * tt % p) % p
  pp = (pp + p - 53 * nn % p * tt % p) % p
  pp = (pp + p - 33 * nn % p) % p
  pp = (pp + p - 4 * tt % p * tt % p * tt % p) % p
  pp = (pp + p - 18 * tt % p * tt % p) % p
  pp = (pp + p - 26 * tt % p) % p
  pp = (pp + p - 8) % p
  dd = (tt + nn + 1) % p  dd = dd * dd % p * ((tt + nn + 1) % p) % p
  when dd == 0 { bad = 1 } else { pb = dd  do inv  wv = (tt + p - h2) % p * pp % p * pr % p }
}
act chkz2 {
  shares fails skips p pb pe pr c mr sv hv h2 nn tt wv bad
  local ip u r1 r2 sh lhs w0 w1 a b d1 d2 d3
  fails = 0  skips = 0
  walk ip from 0 to 6 {
    p = PR[ip]
    pb = 2  do inv  h2 = pr
    walk nn from 0 to 30 {
      walk u from 1 to 31 {
        bad = 0
        sv = u  do half  tt = hv
        a = (tt + nn + h2) % p                ; t + N + 1/2
        b = (tt + nn + 1 + h2) % p            ; t + N + 3/2
        d1 = (tt + nn + 1) % p  d2 = (tt + nn + 2) % p  d3 = (tt + h2) % p
        when d1 * d2 % p * d3 % p == 0 { skips += 1 } else {
          pb = d1 * d1 % p * d1 % p  do inv  r1 = a * pr % p
          pb = d2 * d2 % p * d2 % p  do inv  r2 = r1 * b % p * pr % p
          ; sh = (t+N+1/2)/(t+1/2) * t^3/(t+N+1)^3
          pb = d3 * (d1 * d1 % p * d1 % p) % p  do inv  sh = a * (tt * tt % p * tt % p) % p * pr % p
          lhs = 2 * ((nn + 2) * (nn + 2) % p * (nn + 2) % p * (nn + 2) % p * (nn + 2) % p) % p * r2 % p
          lhs = (lhs + p - (2 * nn + 3) % p * ((5 * nn * nn + 15 * nn + 12) % p) % p * r1 % p) % p
          lhs = (lhs + 8 * (nn + 1) % p) % p
          do wz2  w0 = wv
          tt = (tt + 1) % p  do wz2  w1 = wv
          when bad == 1 { skips += 1 } else {
            when (lhs + p - w1 * sh % p + w0) % p != 0 { fails += 1 }
          }
        }
      }
    }
  }
  say "12/(7 zeta(3)): L R_N(t) = G(N,t+1) - G(N,t) with G = R_N (t-1/2) P/(t+N+1)^3, on a 30 x 30 grid: "
  do report
}

; ---- negative control: change one coefficient of the first P (-40 N t -> -41 N t); the identity must fail ----
act chkneg {
  shares fails skips p pb pe pr c mr sv hv h2 nn tt wv bad
  local ip u r1 r2 sh lhs w0 w1 a b d1 d2 d3
  fails = 0  skips = 0
  walk ip from 0 to 1 {
    p = PR[ip]
    pb = 2  do inv  h2 = pr
    walk nn from 0 to 30 {
      walk u from 1 to 31 {
        bad = 0
        sv = u  do half  tt = hv
        sv = u + nn  do half  a = hv
        sv = u + nn + 1  do half  b = hv
        d1 = (tt + nn + 1) % p  d2 = (tt + nn + 2) % p  d3 = (tt + h2) % p
        when d1 * d2 % p * d3 % p == 0 { skips += 1 } else {
          pb = d1 * d1 % p  do inv  r1 = a * a % p * pr % p
          pb = d2 * d2 % p  do inv  r2 = r1 * (b * b % p) % p * pr % p
          pb = d3 * d1 % p  do inv  sh = a * b % p * pr % p  sh = sh * sh % p
          lhs = (nn + 2) * (nn + 2) % p * (nn + 2) % p * r2 % p
          lhs = (lhs + p - (2 * nn + 3) % p * ((3 * (nn + 1) * (nn + 1) + 3 * (nn + 1) + 1) % p) % p * r1 % p) % p
          lhs = (lhs + (nn + 1) * (nn + 1) % p * (nn + 1) % p) % p
          do wz1  w0 = (wv + p - (tt + p - h2) % p * ((tt + p - h2) % p) % p * (nn * tt % p) % p * pr % p) % p
          tt = (tt + 1) % p  do wz1  w1 = (wv + p - (tt + p - h2) % p * ((tt + p - h2) % p) % p * (nn * tt % p) % p * pr % p) % p
          when bad == 1 { skips += 1 } else {
            when (lhs + p - w1 * sh % p + w0) % p != 0 { fails += 1 }
          }
        }
      }
    }
  }
  say "negative control (one coefficient of the first certificate changed): "
  do report
}

do primes
say "primes: ", PR[0], " ", PR[1], " ", PR[2], " ", PR[3], " ", PR[4], " ", PR[5], "\n"
do chkz1
do chkz2
do chkneg
