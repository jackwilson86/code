/* Simulated panel: 10 funds x 8 periods = 80 rows, one regressor Z, one instrument-free first stage X = Z*b */
data sample;
  do fund=1 to 10;
    do time=1 to 8;
      Z = sin(fund*3 + time*1.7) + cos(fund*time);
      X = 0.8*Z + 0.9*sin(fund*2.1) + 0.9*cos(time*1.3) + 0.3*sin(fund*7 + time*2.3);
      output;
    end;
  end;
run;

proc reg data=sample plots=none;
  model X = Z / hcc HCCMETHOD=0 acov noint;
  ods output acovest=both;
run;
quit;
data both; set both; drop Variable Dependent Model; run;

proc iml;
use sample;
read all var {Z} into Z;
read all var {X} into X;
read all var {time} into time;
read all var {fund} into fundid;
read all var {time} into time_w;   /* as written: the next read overwrites it with fund */
read all var {fund} into time_w;
close sample;
use both;
read all var {Z} into V1W;
close both;

N=nrow(X); K=ncol(X);
bread = inv(Z`*Z);
e = X - Z*(bread*Z`*X);

/* as written: the second read puts fund into time, so both loops cluster on the same variable */
f=unique(time_w); t=unique(time_w);
M1=ncol(f); M2=ncol(t);
qc1 = (N-1)/(N-K)*M1/(M1-1);
qc2 = (N-1)/(N-K)*M2/(M2-1);
S1=0; do i=1 to ncol(f); h=loc(time_w=f[i]); zg=Z[h,:]; eg=e[h]; S1=S1+zg`*eg*eg`*zg; end;
S2=0; do i=1 to ncol(t); h=loc(time_w=t[i]); zg=Z[h,:]; eg=e[h]; S2=S2+zg`*eg*eg`*zg; end;
V11=bread*S1*bread*qc1; V12=bread*S2*bread*qc2;
se_w = sqrt(V11+V12-V1W);
print "as written" M1 M2 V11 V12 se_w;

/* fixed: cluster 1 on fund, cluster 2 on time */
f=unique(fundid); t=unique(time);
M1=ncol(f); M2=ncol(t);
qc1 = (N-1)/(N-K)*M1/(M1-1);
qc2 = (N-1)/(N-K)*M2/(M2-1);
S1=0; do i=1 to ncol(f); h=loc(fundid=f[i]); zg=Z[h,:]; eg=e[h]; S1=S1+zg`*eg*eg`*zg; end;
S2=0; do i=1 to ncol(t); h=loc(time=t[i]); zg=Z[h,:]; eg=e[h]; S2=S2+zg`*eg*eg`*zg; end;
V11=bread*S1*bread*qc1; V12=bread*S2*bread*qc2;
se_f = sqrt(V11+V12-V1W);
print "fixed" M1 M2 V11 V12 se_f;
quit;
