# Derivations

Notation: intensity on the film $I$ (W m$^{-2}$), absorptance $A(T)$,
two-sided radiated power $P(T)=\sigma\,\varepsilon_\Sigma(T)\,T^4$ with
$\varepsilon_\Sigma=\varepsilon_{\rm front}+\varepsilon_{\rm back}$ (total hemispherical).

## 1. Absorptance of a weakly absorbing stack

For layer $i$ with index $n_i$, thickness $d_i$ and absorption coefficient
$\alpha_i\ll 1/d_i$, the absorbed fraction of a normally incident plane wave is

$$
A_i=\frac{\omega\varepsilon_0\,{\rm Im}\,\epsilon_i}{2}\,\frac{\int_i |E|^2dz}{\tfrac12 c\varepsilon_0|E_0|^2}
     = n_i\alpha_i\int_i\left|\frac{E}{E_0}\right|^2dz
     \equiv \alpha_i d_i\,\Gamma_i ,
\qquad \Gamma_i = n_i\left\langle |E/E_0|^2\right\rangle_i ,
$$

using ${\rm Im}\,\epsilon=2n\kappa$ and $\kappa=\alpha\lambda/4\pi$. $\Gamma_i$ is computed from the
lossless field and depends only on the photonic design. Two-photon absorption
with coefficient $\beta_i$ adds $\beta_i I d_i\,\Gamma^{(2)}_i$ with
$\Gamma^{(2)}_i=n_i^2\langle|E/E_0|^4\rangle_i$. Hence

$$
A(T,I)=\sum_i \alpha_i(T)\,d_i\,\Gamma_i \;+\; I\sum_i\beta_i d_i\Gamma^{(2)}_i .
\tag{1}
$$

`tests/test_optics.py` checks (1) against the full complex transfer matrix.

## 2. Runaway threshold

A uniform film reaches equilibrium when $I A(T)=P(T)$. Starting cold, an
equilibrium is reachable iff

$$
I \le I_c \equiv \max_T \frac{P(T)}{A(T)} \qquad\text{(linear absorption)}.
\tag{2}
$$

The maximiser $T_c$ satisfies $d\ln P/d\ln T=d\ln A/d\ln T$, i.e.

$$
\boxed{\;\chi_A(T_c)=4+\chi_\varepsilon(T_c)\;},\qquad
\chi_A\equiv\frac{d\ln A}{d\ln T},\quad
\chi_\varepsilon\equiv\frac{d\ln\varepsilon_\Sigma}{d\ln T}.
\tag{3}
$$

Equilibria with $\chi_A<4+\chi_\varepsilon$ are stable, those above are not.
$T_c$ does not depend on $I$: it is fixed by materials and by the photonic
weights $\Gamma_i$. For thin films $\chi_\varepsilon<0$ (the Planck peak moves
to wavelengths with little phonon absorption), which lowers $T_c$.

**Stack exponent.** Differentiating (1),

$$
\chi_A=\sum_i s_i\,\chi_i,\qquad s_i=\frac{\alpha_i d_i\Gamma_i}{A},\quad \chi_i=\frac{d\ln\alpha_i}{d\ln T}.
\tag{4}
$$

The stack runs away when the *absorption-share-weighted* mean exponent of its
layers reaches $4+\chi_\varepsilon$. A layer with a large exponent is harmless
as long as its share $s_i$ stays small; this is the quantitative content of
"combining extreme materials".

## 3. Closed forms

**Exponential (extrinsic) absorption** $\alpha_i\propto e^{T/T^*}$ in every layer:
$\chi_A=T/T^*$, so

$$
T_c=(4+\chi_\varepsilon)\,T^* \;\to\; 4T^*\ \ (\varepsilon\ \text{const}),
\tag{5}
$$

independent of the absorption level, while $I_c\propto 1/A(300\,{\rm K})$.

**Flat floor plus an activated layer**, $A=A_f+A_a e^{-\Theta/T}$
(e.g. silicon band-tail/free-carrier absorption on top of extrinsic losses).
With $u=A_a e^{-\Theta/T}/A_f$, (4) gives $\chi_A=u\Theta/[T(1+u)]$ and (3) becomes

$$
\frac{A_a}{A_f}\,e^{-\Theta/T_c}=\frac{mT_c}{\Theta-mT_c},\qquad m=4+\chi_\varepsilon .
\tag{6}
$$

For $\Theta\gg mT_c$,

$$
\boxed{\;T_c\simeq\frac{\Theta}{\ln\!\big(\dfrac{A_a}{A_f}\,\dfrac{\Theta}{mT_c}\big)}\;}
\tag{7}
$$

and

$$
I_c=\frac{\sigma\varepsilon_\Sigma T_c^4}{A_f}\Big(1-\frac{mT_c}{\Theta}\Big).
\tag{8}
$$

Consequences:

* Runaway starts when the activated layer carries a share
  $s_a=mT_c/\Theta$ of the absorption (≈0.3 for Si near 500 K), not when it
  dominates.
* Moving the activated layer toward a standing-wave node lowers
  $A_a\propto\Gamma_a$, but $T_c$ rises only **logarithmically** (7), and
  $I_c$ as $T_c^4$. Field engineering buys a bounded gain.
* Lowering the floor $A_f$ raises $I_c$ but *lowers* $T_c$ through the
  ratio $A_a/A_f$: in very clean films the activated layer dominates sooner.

With two-photon absorption $A=A_{\rm lin}(T)+BI$, the reachability condition
$\max_T[P-IA_{\rm lin}-BI^2]\ge0$ gives a quadratic for $I_c$. Evaluating the bracket at the linear $T_c$ gives
a lower bound,
$I_c\ge\big[-A_{\rm eff}+\sqrt{A_{\rm eff}^2+4BP(T_c)}\big]/(2B)$ with
$A_{\rm eff}=A_f\,\Theta/(\Theta-mT_c)$.

## 4. Hotspot from an absorbing particle

Sheet conductance $G=\sum_i\kappa_i d_i$. Linearising about the uniform
equilibrium $T_0$ with stiffness $K=P'(T_0)-IA'(T_0)$ (which vanishes at
$T_c$), the healing length is $L=\sqrt{G/K}$. A disk of radius $a\ll L$
absorbing $q_0=QI$ gives the centre rise

$$
\Delta T_0=\frac{q_0a^2}{2G}\Big[\ln\frac{2L}{a}-\gamma_E+\frac12\Big].
\tag{9}
$$

Requiring the centre to stay below the upper (unstable) uniform root $T_u$
gives the minimum conductance, solved by fixed-point iteration because $L$
depends on $G$:

$$
G_{\min}=\frac{q_0a^2}{2(T_u-T_0)}\Big[\ln\frac{2}{a}\sqrt{\frac{G_{\min}}{K}}-\gamma_E+\frac12\Big].
\tag{10}
$$

A spreader of conductivity $\kappa_s$, density $\rho_s$ and absorption
coefficient $\alpha_s$ that supplies $G_{\min}$ costs

$$
\Delta\sigma=\rho_s\,G_{\min}/\kappa_s,\qquad \Delta A\approx\alpha_s\Gamma_s G_{\min}/\kappa_s .
\tag{11}
$$

The relevant figures of merit are $\kappa_s/\rho_s$ (mass) and
$\kappa_s/\alpha_s$ (heating). The second rules out graphene at GW m$^{-2}$
despite its conductivity: one monolayer absorbs 2.3 %.

## 5. Other radiatively cooled optics

(3)–(4) hold for any film that sheds heat only by radiation:

* metals: Hagen–Rubens $A\propto\sqrt{\rho_e(T)}$ gives $\chi_A\le 1/2$, so
  a metal reflector cannot run away; its limit is a temperature ceiling;
* quarter-wave mirrors for space laser relays or beamed-power optics: the
  field decays into the mirror so the floor saturates with pair number while
  emission keeps growing; a semiconductor high-index layer reintroduces
  runaway through (7).
