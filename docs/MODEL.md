# Model specification and scope

The decision probability is

\[
P(y_{it}=1\mid\mathcal F_{t-1})=\operatorname{logit}^{-1}
\left\{\kappa_{r}\left[d_D+b_{it}(d_C-d_D)+\omega\Delta W_{it}\right]\right\}.
\]

Here choice 1 means cooperation, d_C and d_D are payoff differences conditional on a cooperating or defecting opponent, b is a subjective probability updated after the current choices, and r is a predefined binary incentive environment. The belief update is b_{i,t+1}=b_{it}+lambda_r(y_{-i,t}-b_{it}). The sensitivity and opportunity coefficients are positive; learning rates are logistic transforms in (0,1).

In the empirical version, payoff differences are normalized by 100 ECU; b starts at 0.5 in each new game. Regime classification uses the sign of delta/(1-delta)*(R-P) - (T-R+P-S), a risk-dominance comparison restricted to grim-trigger versus always-defect strategies. T, R, P, S are the given stage-game payoffs; delta is the experiment's continuation probability. This is not a classification of macroeconomic regimes.

The opportunity proxy is log(1+delta/(1-delta)*R/100) - log(1+delta/(1-delta)*P/100), comparing stylized persistent mutual cooperation and persistent mutual defection. It is a declared scenario-based utility difference, not the estimated continuation value of a fully solved dynamic game.

A marginal Bernoulli choice criterion with analytic score is maximized from multiple starting values. The empirical version aggregates score contributions by session (10 clusters). Reported t/F references use nine degrees of freedom, with limited small-cluster reliability. The ordinary ROC CI from roctab is not cluster-adjusted and is not used for inferential claims. Nash distance uses the fitted, opportunity-augmented one-stage game, not the entire repeated game.

Further work: rematched-panel Monte Carlo, small-cluster calibration, alternative initial beliefs and cross-game learning, continuation specifications and held-out sessions.
