/* ff_bunyakovsky.gp -- exact function-field Bateman-Horn / Bunyakovsky analog
 *
 * For F in F_q[t][x] with deg_x F = m, and each argument degree d, compute
 * (all counts EXACT, zero statistical error):
 *   emp  : # of arguments a with deg_t a = d exactly (leading coeff in F_q^*,
 *          the d lower coeffs free over F_q) such that F(a) is irreducible in F_q[t]
 *   emp2 : same count via factorization degree-profile (independent cross-check)
 *   S    : partial singular series over monic irreducible P of degree <= B
 *   Ed   : naive expectation  S * (q-1) q^d / (m d)     ('log' = t-degree)
 *   kap  : emp / Ed
 *
 * Requires PARI/GP >= 2.11 (ffembed / ffmap).  Run:  gp -q ff_bunyakovsky.gp
 */

default(parisize, "2G");

/* all q = p^f elements of F_q as t_FFELT, in the F_p-basis {g^0,...,g^{f-1}} */
FQ(g, p, f) = vector(p^f, i, my(d = digits(i-1, p)); \
  sum(j = 1, #d, d[j] * g^(#d - j)));

/* # of DISTINCT roots of univariate Fx over a finite field of size qn:
 * deg gcd(Fx, x^{qn} - x). */
ndistinctroots(Fx, qn) = {
  if(poldegree(Fx) <= 0, return(0));
  my(v = variable(Fx), xm = Mod(v, Fx));
  poldegree(gcd(Fx, lift(xm^qn) - v));
};

/* reduce an F_q[t] coefficient c (t_POL in t, or scalar) into F_{q^n}:
 * substitute t = theta and map F_q scalars through emb. */
redcoef(c, emb, theta) = {
  my(v = Pol(c, 't), s = theta * 0);
  for(k = 0, poldegree(v), s += ffmap(emb, polcoef(v, k)) * theta^k);
  s;
};

/* partial singular series prod_{deg P <= B} (1 - w_P/|P|)/(1 - 1/|P|)^m.
 * We range theta over F_{q^n}, keep only degree-n generators (one irreducible
 * P has n conjugate roots giving identical local factor), and weight by 1/n. */
S_partial(F, m, q, g, p, f, B) = {
  my(S = 1.0, mm = poldegree(F, 'x));
  for(n = 1, B,
    my(qn = q^n);
    if(n == 1,
      my(E = FQ(g, p, f));
      for(i = 1, qn,
        my(theta = E[i],
           Fx = sum(j = 0, mm, subst(Pol(polcoef(F, j, 'x), 't), 't, theta) * 'x^j),
           om = ndistinctroots(Fx, qn));
        S *= (1 - om/qn) / (1 - 1/qn)^m);
    ,
      my(u = ffgen(qn, 'u), emb = ffembed(g, u), E = FQ(u, p, f*n));
      for(i = 1, qn,
        my(theta = E[i], dg = n);
        fordiv(n, e, if(theta^(q^e) == theta, dg = e; break));
        if(dg != n, next);
        my(Fx = sum(j = 0, mm, redcoef(polcoef(F, j, 'x), emb, theta) * 'x^j),
           om = ndistinctroots(Fx, qn));
        S *= ((1 - om/qn) / (1 - 1/qn)^m)^(1.0/n));
    );
  );
  S;
};

/* main experiment for one (family,q).  dmax bounded so q^dmax stays feasible. */
run(fname, F, m, q, dmax, B) = {
  my(p = factor(q)[1,1], f = valuation(q, p), g = ffgen(q, 'w), E = FQ(g, p, f));
  my(S = S_partial(F, m, q, g, p, f, B));
  for(d = 1, dmax,
    my(cnt = 0, cnt2 = 0);
    /* leading coeff index in [2,q] (index 1 is the zero element -> nonzero lead);
     * the d lower coeff indices range over [1,q] (all of F_q). */
    forvec(vv = vector(d + 1, k, if(k == d + 1, [2, q], [1, q])),
      my(a = E[vv[d+1]] * 't^d + sum(i = 1, d, E[vv[i]] * 't^(i-1)),
         Fa = subst(F, 'x, a));
      cnt += polisirreducible(Fa);
      my(fc = factor(Fa));
      cnt2 += (matsize(fc)[1] == 1 && fc[1,2] == 1);
    );
    my(M = m*d, Ed = S * (q-1) * q^d / M, kap = if(Ed == 0, 0, cnt/Ed));
    printf("%-22s q=%d d=%d  emp=%d  emp2=%d  S=%.6f  Ed=%.4f  kappa=%.4f\n",
           fname, q, d, cnt, cnt2, S*1., Ed*1., kap*1.);
  );
};

/* ================= experiments ================= */
/* tame control: x^2 + t*x + 1 over ODD q  -> kappa should tend to 1 */
run("tame x^2+t*x+1", 'x^2 + 't*'x + 1, 2, 3, 6, 4);
run("tame x^2+t*x+1", 'x^2 + 't*'x + 1, 2, 5, 5, 4);
run("tame x^2+t*x+1", 'x^2 + 't*'x + 1, 2, 9, 4, 4);

/* Artin-Schreier: fixed divisor t at q=p (S=0); genuine test at q=p^f, f>1 */
run("AS x^2-x-t",       'x^2 - 'x - 't, 2, 2, 12, 4);
run("AS x^2-x-t",       'x^2 - 'x - 't, 2, 4, 8, 4);
run("AS x^2-x-t",       'x^2 - 'x - 't, 2, 8, 6, 3);
run("AS x^3-x-t",       'x^3 - 'x - 't, 3, 3, 8, 4);
run("AS x^3-x-t",       'x^3 - 'x - 't, 3, 9, 4, 3);

/* inseparable: polynomial in x^p */
run("insep x^4+t (p=2)", 'x^4 + 't, 4, 2, 10, 4);
run("insep x^4+t (p=2)", 'x^4 + 't, 4, 4, 6, 3);
run("insep x^6+t (p=3)", 'x^6 + 't, 6, 3, 7, 3);

/* Frobenius base-change: x^p - t */
run("frob x^2-t (p=2)",  'x^2 - 't, 2, 2, 12, 4);
run("frob x^2-t (p=2)",  'x^2 - 't, 2, 4, 8, 4);
run("frob x^3-t (p=3)",  'x^3 - 't, 3, 3, 8, 4);
