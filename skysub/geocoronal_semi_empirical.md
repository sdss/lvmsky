# Semi-empirical geocoronal Hα model

For exposure \(i\) in far-sky calibration field \(f(i)\), the model for the measured Hα brightness is

$$
\widehat R_i = G_i + B_{f(i)}, \qquad
G_i = P_i \exp\!\left[\beta_0+\boldsymbol\phi(\mathbf x_i)^\mathsf{T}\boldsymbol\beta\right].
$$

\(P_i\) is the physical geocoronal prediction, \(B_f\) is a constant Hα background fitted for each WHAM field, and \(\boldsymbol\phi\) is a basis of smooth functions of the observing context \(\mathbf x_i\). The exponential is a positive, dimensionless correction. The science predictor returns \(G_i\) in Rayleighs above the atmosphere.

## Physical prediction

The ray starts at Las Campanas. Its direction and the Sun's direction are evaluated at mid-exposure from the UTC start time and the ICRS pointing. The shadow is a cylinder aligned with the Sun–Earth axis, with radius \(R_\oplus+102\,\mathrm{km}\). If \(\mathbf r_0\) is the observatory position, \(\hat{\mathbf u}_i\) the target direction, and \(\Pi_{\perp,i}\) the projection perpendicular to the solar direction, the exit distance solves

$$
\left\|\Pi_{\perp,i}(\mathbf r_0+s_{\mathrm{exit},i}\hat{\mathbf u}_i)\right\|
=R_\oplus+102\,\mathrm{km}.
$$

The direct column integrates an empirical radial hydrogen density along the ray beyond that boundary. The altitude is \(z_i(s)=\|\mathbf r_0+s\hat{\mathbf u}_i\|-R_\oplus\), and \(T_{\mathrm{O_2},i}(s)\) is the incoming solar Lyβ transmission.

$$
C_i(H_i) = \int_{s_{\mathrm{exit},i}}^\infty
 \left(1+\frac{z_i(s)}{H_i}\right)^{-3}
 T_{\mathrm{O_2},i}(s)\,ds .
$$

The O₂ term is \(\exp(-\tau_{\mathrm{O_2}})\). The optical-depth approximation integrates toward the Sun using an exponential O₂ profile with a 10 km scale height, normalized to unit vertical optical depth at 135 km. The implementation applies it near the shadow edge out to a solar-ray tangent altitude of 320 km. The power-law hydrogen profile is an effective density shape. Its fitted scale \(H_i\) does not by itself determine a temperature or an absolute hydrogen abundance.

The template combines that column with diffuse emission, a cascade correction, and first-order tropospheric in-scattering.

$$
P_i =
\left(\frac{I_{\mathrm{EVE},i}}{I_{\mathrm{ref}}}\right)^\gamma
\left[
\frac{A_i C_i(H_i)+(1\,\mathrm R)\exp[-h_{\mathrm{cyl},i}/(10\,\mathrm{Mm})]}
     {1-c_i}
+\omega A_i S_i
\right].
$$

\(I_{\mathrm{EVE},i}\) is the interpolated SDO/EVE Lyβ irradiance at Earth's distance, and \(I_{\mathrm{ref}}\) is the irradiance corresponding to the training median in log space. \(h_{\mathrm{cyl},i}=z_i(s_{\mathrm{exit},i})\) sets the diffuse contribution. The cascade fraction \(c_i\) uses a fixed fit to the WHAM Balmer line ratio, evaluated at the tabulated shadow height with separate curves for the two halves of the night. The in-scattering term \(S_i\) integrates a reference geocoronal sky over the visible hemisphere, using the molecular scattering phase function and the LCO extinction curve at Hα. The angular template uses a fixed reference density scale of 2.3 Mm. The fit sets \(0\leq\omega\leq1\).

Let \(t_i\) be time in units of four hours from 04:30 UTC, \(\mathbf q_i\) the annual sine and cosine, and \(\mathbf F_i\) the standardized previous-day and trailing 81-day F10.7. The two physical fit functions are linear in these variables in log space.

$$
\begin{aligned}
\log A_i &= a_0+\mathbf a^\mathsf{T}[t_i,\mathbf q_i,t_i\mathbf q_i,\mathbf F_i],\\
\log H_i &= b_0+\mathbf b^\mathsf{T}[\mathbf F_i,t_i,\mathbf q_i].
\end{aligned}
$$

## Empirical correction and fit

The 82 basis terms fall into four groups.

| Group | Functions |
| --- | --- |
| Viewing geometry | Cubic splines in \(\log(1+h/(1\,\mathrm{Mm}))\), log airmass, and solar elevation. Azimuth harmonics and cosine of Sun–target separation describe viewing direction. Selected products use a height gate \(h/(h+1\,\mathrm{Mm})\). |
| Time and season | A cubic spline in hours from 04:30 UTC, annual sine and cosine terms, and products of time with season, height gate, and log airmass. |
| Solar activity | Previous-day and trailing 81-day F10.7, previous-day and trailing 27-day FISM2 Lyβ, and interpolated SDO/EVE Lyβ. This group includes products with the height gate and splines in 81-day F10.7 and EVE Lyβ. |
| Additional interactions | Products of 81-day F10.7, 27-day FISM2 Lyβ, and EVE Lyβ with time, solar elevation, annual harmonics, and Sun–target separation cosine. Other products couple viewing direction with time or solar elevation, and the height gate with season. |

Here \(h\) is the notebook's tabulated shadow height, which also enters the cascade prescription. The cylindrical ray calculation supplies the separate height \(h_{\mathrm{cyl}}\) in the physical template. The six cubic spline inputs each use four knots at the training minimum, terciles, and maximum. The spline values are held constant beyond their endpoint knots. Each basis column is centered and scaled on the training rows.

The F10.7 windows end on the previous UTC day, as do the FISM2 windows. FISM2 uses the 102.5–102.6 nm bin. EVE uses the observed 102.46–102.70 nm integral and interpolates between quality-screened daily values at noon UTC. Both Lyβ inputs are adjusted from 1 AU to Earth's distance at mid-exposure. The EVE interpolation can use a later daily measurement, so this formulation is suited to retrospective reduction.

The physical template is fitted first, with a temporary constant background for each calibration field. Once it is fixed, the model estimates the empirical coefficients and refits the field backgrounds with the robust objective

$$
\min_{\beta_0,\boldsymbol\beta,\{B_f\}}\;
\sum_i \ell\!\left(\frac{R_i-\widehat R_i}
 {\sqrt{\sigma_i^2+(0.25\,\mathrm R)^2}}\right)
+\sum_k \ell\!\left(\frac{\beta_k}{0.12}\right),
\qquad
\ell(u)=\sqrt{1+u^2}-1 .
$$

\(\sigma_i\) is the measured line-fit uncertainty. The 0.25 R floor limits how strongly very small formal errors can weight the fit. The penalty shrinks the standardized shape coefficients. The intercept \(\beta_0\) and field backgrounds are unpenalized. The unanchored ML brightness guided the choice of basis functions by comparing smooth approximations of \(\log(G_{\rm ML}/P)\). The coefficients used for prediction are fitted to measured Hα on the training nights.

## Optional same-half-night scaling

The model can use far-sky measurements \(R_j\) from other fitted WHAM fields in the same half-night as the target. It fits a scale \(k\) and a nuisance offset \(a\) to \(R_j-B_{f(j)} \simeq kG_j+a\) with weights

$$
w_j = \frac{\exp[-|t_j-t_\star|/(1\,\mathrm h)]}
              {\sigma_j^2+(0.25\,\mathrm R)^2}.
$$

The fit minimizes

$$
\sum_j w_j\left[R_j-B_{f(j)}-kG_j-a\right]^2
+\left(\frac{k-1}{0.2}\right)^2+
\left(\frac{a}{0.4\,\mathrm R}\right)^2 .
$$

The target prediction is \(\max(k,0.2)\,G_\star\). The offset absorbs anchor background errors and stays out of the target prediction. With no usable anchors, the prediction is \(G_\star\). The reported uncertainty from this step covers the fitted scale only.

`predict_night` can read the far-sky measurement CSV generated by the notebook. The loader converts the fitted fluxes and uncertainties to Rayleighs at the sky pointings' airmasses and selects the observing night. Use `load_night_anchors` to inspect or reuse that table before prediction.

## Evaluation and domain

The notebook uses five night-grouped folds and scores the same 12,508 far-sky exposures for all three models. The residual is measured total Hα minus predicted total Hα, including the fitted field background. MAD is the median absolute deviation about the median residual.

| Model | All far sky MAD | 1,000–5,000 km MAD |
| --- | ---: | ---: |
| Physical template | 0.288 R | 0.242 R |
| Semi-empirical | 0.211 R | 0.183 R |
| ML context model | 0.186 R | 0.163 R |

These scores compare predictions of the blended line. The choice of basis was explored on this survey sample. The predictor flags geometry outside its operating range when the target is at or below 15°, the Sun is at or above −12°, the tabulated shadow height is outside 0–15 Mm, or a solar input is more than three days old. Predictions outside the training dates carry a separate flag.

[Predictor implementation and usage](geocoronal_semi_empirical.py) · [Physical template](geocoronal_physical_model.py)
