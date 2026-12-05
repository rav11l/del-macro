// Original DEL three-equation NK model. Deviations, annualized inflation and rate.
var x p i d u m;
varexo ed eu em;
model(linear);
 x = x(+1) - 0.25*(i-p(+1)) + d;
 p = 0.99*p(+1) + 0.40*x + u;
 i = 1.50*p + 0.40*x + m;
 d = 0.65*d(-1)+ed;
 u = 0.50*u(-1)+eu;
 m = 0.65*m(-1)+em;
end;
shocks;
 var ed; stderr 1;
 var eu; stderr 1;
 var em; stderr 1;
end;
steady;
check;
stoch_simul(order=1,irf=12,nograph) x p i;
// For a one-point impact on i, divide every monetary IRF by i_em(1).
