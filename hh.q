/ hh.q — the Householder transformation in q: reflect, triangularise, solve, stream.
/ A matrix here is a list of COLUMNS, as a kdb+ table already is: t`a`b`c is a matrix, with no flip.
/ R, the triangle that comes out, is the exception: a list of rows, as it prints.
/ Dot products use mmu, not wsum or sum: those skip nulls, and would hide a singular matrix.
/ Load: q hh.q        Test: q dump.q

/ ======================= one reflection =======================
/ house x: (v; tau; beta) such that x - tau*v*(v.x) is beta,0 0 0 …   v starts with 1; |beta| is the length of x
.hh.house:{[x] a:x 0; t:1_x;
  if[all 0f=t; :(1f,t;0f;a)];                                / already flat: nothing to reflect
  m:max abs x; n:m*sqrt sum u*u:x%m;                         / length, scaled so squares cannot overflow
  b:$[a<0;n;neg n];                                          / the sign opposite a, so a-b never cancels
  (1f,t%a-b;(b-a)%b;b)}
.hh.refl:{[v;tau;C] C-(tau*C mmu v)*\:v}                     / reflect every column of C, at once

/ ======================= QR =======================
/ The state is (columns left; the v's; the taus; R so far). Each step eats one column and one row.
.hh.step:{[s] C:s 0; h:.hh.house C 0;
  D:$[1<count C;.hh.refl[h 0;h 1;1_C];()];
  (1_'D;s[1],enlist h 0;s[2],h 1;s[3],enlist((count s 2)#0f),h[2],first each D)}
.hh.qr:{[C] C:"f"$C; if[count[C]>count C 0;'"qr: more columns than rows"];
  `V`T`R!1 _ .hh.step/[count C;(C;();();())]}
.hh.hit:{[y;k;v;t] u:k _ y; (k#y),u-v*t*v mmu u}             / reflector k acts on y from row k down
.hh.qty:{[f;y] .hh.hit/[y;til count f`T;f`V;f`T]}            / Q'y: the reflections, in order
.hh.qy:{[f;y] .hh.hit/[y;reverse til count f`T;reverse f`V;reverse f`T]} / Qy: the same, backwards
.hh.q:{[f] .hh.qy[f]each{@[x#0f;y;:;1f]}[count f[`V]0]each til count f`T} / Q's columns, if you must

/ ======================= least squares =======================
.hh.bsub:{[R;b] n:count b;                                   / solve Rx = b from the bottom row up
  {[R;b;x;i] x[i]:(b[i]-R[i] mmu x)%R[i;i]; x}[R;b]/[n#0f;reverse til n]}
.hh.eye:{(2#x)#1f,x#0f}
.hh.fit:{[C;y] f:.hh.qr C; n:count C; d:.hh.qty[f;"f"$y]; e:n _ d;
  b:.hh.bsub[f`R;n#d]; rss:e mmu e;                          / the rows below n are the residual
  Ri:.hh.bsub[f`R]each .hh.eye n;
  `b`se`rss!(b;sqrt(rss%count[y]-n)*sum Ri*Ri;rss)}
.hh.ls:{[C;y] .hh.fit[C;y]`b}
.hh.lm:{[t;y;xs] xs,:(); r:.hh.fit[enlist[count[t]#1f],t xs;t y];
  ([] name:`const,xs; b:r`b; se:r`se; tval:r[`b]%r`se)}

/ ======================= streaming =======================
/ Keep only R of (X|y): k by k, for ever. New rows go under it, and the stack is triangularised again.
.hh.new:{(2#x)#0f}
.hh.fold:{[R;C] (.hh.qr flip[R],'"f"$C)`R}                   / fold a batch (columns, y last) into R
.hh.merge:{[A;B] .hh.fold[A;flip B]}                         / two R's into one: for peach and for gateways
.hh.coef:{[R] n:count[R]-1; .hh.bsub[n#'n#R;n#R[;n]]}
.hh.rss:{x*x:last last x}                                    / the corner, squared

/ ======================= a tickerplant subscriber =======================
.hh.S:(enlist`)!enlist(::)                                  / sym -> its R, after a sentinel row
.hh.lam:1f                                                   / forgetting per batch; 1 forgets nothing
.hh.feat:{[x] (count[x]#1f;x`spr;sqrt x`part;x`slip)}        / const, spread, root participation | slippage
.hh.on:{[s;C] .hh.S[s]:.hh.fold[sqrt[.hh.lam]*$[s in key .hh.S;.hh.S s;.hh.new count C];C];}
.hh.upd:{[x] g:group x`sym; {[x;s;i] .hh.on[s;.hh.feat x i]}[x]'[key g;value g];}

/ ======================= lab data: no random numbers, so every machine gets the same digits =======
.hh.u:{[a;n] (a*1+til n) mod 1f}                             / multiples of an irrational, mod 1: evenly spread
.hh.sim:{[n;k] s:1+4*.hh.u[sqrt 2;n]; p:.2*.hh.u[sqrt 3;n];
  ([] sym:n#`ABC; spr:s; part:p; slip:.2+(.5*s)+(k*sqrt p)+6*.hh.u[sqrt 5;n]-.5)}
.hh.near:{[e;n] m:100+.hh.u[sqrt 2;n]; (n#1f;m;m+e*.hh.u[sqrt 3;n])} / const, mid, microprice: e apart
