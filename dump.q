/ dump.q — the tests. One line each, PASS or FAIL, then timings; dumpResults.txt keeps them.
/ Run: q dump.q
system"l hh.q";
.t.L:(); .t.F:0;
.t.out:{-1 x; .t.L,:enlist x;}
.t.run:{[name;f;tol] r:@[{(1b;x[])};f;{(0b;x)}]; e:$[r 0;"f"$r 1;0w]; p:e<=tol; .t.F+:not p;
  .t.out(52$name),(-14$string e),(-9$string tol),"  ",$[p;"PASS";"FAIL"],$[r 0;"";"  '",r 1];}
.t.mx:{max abs raze x}

.t.out"1 - one reflection";
.t.run["house 2 -1 2: beta is -3";{abs 3+last .hh.house 2 -1 2f};1e-15];
.t.run["house 2 -1 2: tail reflects to zero";{h:.hh.house x:2 -1 2f; .t.mx -3 0 0f-x-h[0]*h[1]*h[0] mmu x};1e-14];
.t.run["house: flat vector, tau 0";{.hh.house[5 0 0f]1};0f];
.t.run["house: no overflow at 1e200";{abs 1+last[.hh.house 3 4f*1e200]%5e200};1e-14];
.t.run["a reflection twice is the identity";{h:.hh.house 2 -1 2f; C:(1 2 3f;4 5 6f);
  .t.mx C-.hh.refl[h 0;h 1;.hh.refl[h 0;h 1;C]]};1e-13];

.t.out"2 - QR";
A:(12 6 -4f;-51 167 24f;4 -68 -41f);
.t.run["R of the textbook 3x3";{.t.mx(.hh.qr[A]`R)-(-14 -21 14f;0 -175 70f;0 0 -35f)};1e-12];
.t.run["QR = A";{f:.hh.qr A; .t.mx A-flip flip[.hh.q f]mmu f`R};1e-12];
.t.run["Q'Q = I";{q:.hh.q .hh.qr A; .t.mx .hh.eye[3]-q mmu flip q};1e-14];
.t.run["wide matrix refused";{$[`err~@[.hh.qr;(1 2f;3 4f;5 6f);{`err}];0f;1f]};0f];

.t.out"3 - least squares";
F:.hh.sim[10000;12f]; X:.hh.feat F;
.t.run["fills: fit against lsq";{.t.mx .hh.ls[3#X;X 3]-first enlist[X 3]lsq 3#X};1e-9];
.t.run["fills: 0.2 0.5 12 recovered";{.t.mx .hh.ls[3#X;X 3]-.2 .5 12};.3];
.t.run["residual sum of squares";{r:.hh.fit[3#X;X 3]; e:X[3]-sum r[`b]*3#X; abs -1+(e mmu e)%r`rss};1e-9];
.t.run["lm runs on a table";{t:.hh.lm[F;`slip;`spr`part]; abs 3-count t};0f];
.t.run["collinear, e=1e-6: slopes to 1e-4";{C:.hh.near[1e-6;1000]; .t.mx 2 3f-1_.hh.ls[C;sum 1 2 3f*C]};1e-4];

.t.out"4 - streaming";
B:{X[;x]}each 100 cut til 10000;
S:.hh.fold/[.hh.new 4;B];
.t.run["100 batches against one fit";{.t.mx .hh.coef[S]-.hh.ls[3#X;X 3]};1e-9];
.t.run["rss from the corner of R";{abs -1+.hh.rss[S]%.hh.fit[3#X;X 3]`rss};1e-9];
.t.run["8 partitions, peach and merge";{P:.hh.fold[.hh.new 4]peach{X[;x]}each 1250 cut til 10000;
  .t.mx .hh.coef[.hh.merge/[P]]-.hh.coef S};1e-9];
.t.run["subscriber, per sym";{.hh.upd each 100 cut F; .t.mx .hh.coef[.hh.S`ABC]-.hh.coef S};1e-9];

.t.out"5 - timings, ms";
G:.hh.feat .hh.sim[1000000;12f];
.t.out"fit, 1m rows x 3    ",string system"t .hh.ls[3#G;G 3]";
.t.out"lsq, 1m rows x 3    ",string system"t enlist[G 3]lsq 3#G";
.t.out"1000 folds, 1 row   ",string system"t:1000 .hh.fold[S;X[;enlist 7]]";
.t.out $[.t.F;string[.t.F]," FAILED";"all passed"];
`:dumpResults.txt 0: .t.L;
exit .t.F
