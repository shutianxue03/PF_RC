# Response letter: answers only

*Line numbers refer to Manuscript_tracked_changes.docx (Word, with all changes shown).*

## Editor, Comment 1 (code sharing)

All code used in this study is publicly available without restrictions at https://github.com/shutianxue03/PF_RC, as stated in the Data Availability statement. The repository contains the code needed to analyze the data and reproduce all figures, including the analyses added in this revision.

## Editor, Comment 2 (Ethics Statement)

We have changed the subheading to "Ethics Statement" [line 730].

## Editor, Comment 3 (source file)

We have uploaded the manuscript source files: the revised manuscript in .tex format, both with changes marked and as a clean version, and the clean version also in .docx format.

## Editor, Comment 4 (figure files)

We have uploaded each figure as a separate TIFF file.

## Editor, Copyright (Figure 1B)

We drew the images in Figure 1B ourselves. The same panel was previously published in Xue et al. (2024, J. Neurosci.), of which the first author of the present study is also the first author. We now credit that article in the Figure 1 caption [Figure 1 caption, line 77] and [have obtained written permission from the Society for Neuroscience to republish the panel under a CC BY 4.0 license (attached) / have replaced the panel with a newly drawn version].

## Reviewer 1, Comment 1

We now note that the model was constrained by data from a narrow range of near-threshold signal contrasts [Main text, lines 706–710]. Following the reviewer's suggestion, we simulated an experiment in which Gabor contrast varied [Appendix D, lines 1444–1490; Figure S7]. In external noise, the predicted slopes (β ≈ 1.8) fell within the range reported for similar noise rather than below it. This is consistent with the reviewer's point that our static, spatially filtered noise likely reduced intrinsic uncertainty. The selected model also contains no multiplicative noise, so it does not make the slopes any shallower. As an additional check, we simulated the same experiment without external noise. There, the model predicted shallower slopes than typically reported, as expected for a model without intrinsic uncertainty or a nonlinear transducer. We note this as a limitation [Main text, lines 706–710].

## Reviewer 1, Comment 2

We have fixed the wording accordingly [line 638]

## Reviewer 2, Comment 1

We added a new supplementary section [Appendix E, lines 1491–1541] and figure [Figure S8] testing whether the SDT criterion is related to the template and internal-noise estimates. The reviewer's concern was partly confirmed: observers who were more conservative at the lower than at the upper vertical meridian had relatively lower orientation gain and higher additive noise there, consistent with fewer false alarms being available for template estimation. However, the criterion did not account for the correlations between the HVA of contrast sensitivity and the HVA of orientation gain or additive noise, and controlling for it did not reveal any VMA relation with contrast sensitivity [Appendix E, lines 1521–1529; Discussion, lines 601–609].

## Reviewer 2, Comment 2

We computed efficiency for each observer and location as the squared ratio of the ideal observer's contrast to the observer's contrast at matched d′ (shown below). Efficiency was higher at the lower than at the upper vertical meridian, consistent with the VMA (p=.051), but did not show HVA (p>.1), because titration left d′ slightly higher at the vertical than at the horizontal meridian, offsetting the HVA in contrast sensitivity. 

Because efficiency does not provide the intended realignment with Figure 3A–B, we did not add it to the manuscript. Instead, we revised the text to state explicitly that contrast was titrated to equate performance, so that location differences appear in the contrast required (Figure 3A–B) rather than in d′ (Figure 3C) [lines 236–238; Figure 3 caption, lines 224–226].

## Reviewer 2, Comment 3

We added the suggested sentence where gain and width are first interpreted [lines 125–126] and replaced "sensitivity" with "gain" in the second sentence [lines 332–333]. Throughout the manuscript, we now refer to the tuning parameters descriptively as orientation and spatial-frequency gain and width, and use "sensitivity" and "selectivity" only when interpreting them within the template-matching framework.

## Reviewer 2, Comment 4a

We now include these references [lines X-X, X-X]

## Reviewer 2, Comment 4b

We now include this reference as well as XX [lines X-X, X-X]

## Reviewer 2, Comment 5a

We tested this correlation and found that (1) orientation gain and additive noise were negatively correlated across observers and locations (Panel A), and (2) their asymmetries showed the same negative relation for both the HVA (Panel B, only additive noise) and the VMA (Panel C, both additive and shared noise). 

Because a more conservative criterion both lowers the estimated gain and raises the estimated noise (see our response to Comment #1), we recomputed the asymmetry correlations while controlling for the difference in SDT criterion. The HVA correlation was preserved, indicating that it is not driven by the criterion, whereas the VMA correlation disappeared, indicating that it reflects the shared influence of the criterion.

## Reviewer 2, Comment 5b

As described in our response to Comment 3, "orientation sensitivity" is now "orientation gain" throughout, including at the instances noted here [lines 498–499, 510–511, 537], and the template-matching framing is stated where gain is first interpreted [lines 125–126].

## Reviewer 2, Comment 5c

We added this analysis [Appendix F, lines 1542–1576; Figure S9; Results, lines 480–487]. Orientation gain and additive noise were negatively correlated across observers and locations, and so were their HVAs and VMAs. After controlling for the difference in SDT criterion, the HVA correlation was preserved, whereas the VMA correlation disappeared. This echoes our response to Comment 1: a more conservative criterion at the lower vertical meridian both lowers the estimated gain and raises the estimated noise, inducing a correlation between them.

## Reviewer 2, Comment 6

Yes. In our data, the HVA and VMA in contrast sensitivity were uncorrelated across observers, consistent with previous reports; we now report this in the Discussion [line 544].

## Reviewer 2, Comment 7

We now specify that the perceptual template model characterizes the template by its gain without specifying its shape, and note that, in the presence of internal noise, even the optimal template need not be identical to the signal [lines 563–568].

## Reviewer 2, Comment 8

We have clarified we have fewer data to assess the VMA than the HVA and discuss how this may influence our findings [lines 621–625]

## Reviewer 2, Comment 9a

We added Murray (2011) and Neri (2018) [lines 637–640]. We did not add Tjan & Nandy (2006) here because our design minimized intrinsic uncertainty (placeholders, a precued fixed target location), so uncertainty is unlikely to be a major source of mismatch in our data.

## Reviewer 2, Comment 9b

We computed the bounds on human–model agreement following Neri and Levi (2006). Human–model agreement fell slightly below the lower bound (Panel A), and so did the agreement predicted by the fitted model. A likely reason is that the bounds assume the responses to the two presentations of the same stimulus are independent (Neri & Levi, 2006, Appendix A, Eq. 4), whereas our data violate this assumption: response consistency exceeded the value expected under independence (Figure 8A, right), which the model attributes to shared noise.

We therefore recomputed the bounds without this assumption (Panel B). For each trial i, the fitted model gives the probability of a "present" response on a single pass, p_i, and the probability of the same response on both passes, x_i, which includes the contribution of shared noise. The consistency added by shared noise is κ = mean over trials of [x_i − (p_i² + (1 − p_i)²)], and the consistency expected under independence is x* = x − κ, where x is the observed human–human agreement. Applying the original bounds to x* gives lower bound L* = x* and upper bound U* = (1 + √(2x* − 1))/2. Both the human data and the model predictions fell within these bounds, close to the upper bound. That is, once shared noise is accounted for, the model predicts the observers' responses nearly as well as any model based on the stimulus could. Because κ is estimated from the model's shared noise, which may partly reflect stimulus-driven computations not captured by the template, we treat this analysis as exploratory.
Finally, the shortfall from the original lower bound did not differ across locations, in either the human data (one-way repeated-measures ANOVA: F(3,33) = XX, p = XX) or the model predictions (F(3,33) = XX, p = XX; Panel C). Therefore, it cannot contribute to the HVA or VMA. Because this analysis does not change our conclusions, we have not added it to the manuscript, but we would be happy to include it as a supplementary figure if the reviewer finds it useful.

## Reviewer 2, Comment 10

We now mention this study [lines X-X]

## Reviewer 2, Comment 11

We now remind readers that observers were informed of the target location at the start of each block and judged only the target stimulus, which makes this assumption reasonable [lines 648–650]. We also replaced "distractors" with "non-target stimuli" throughout, consistent with the Methods [lines 69–70, 647 and 836].

## Reviewer 2, Comment 12

We have added the relevant references  [lines X-X]

## Reviewer 2, Comment 13

We now mention this possibility [lines 748–750]

## Reviewer 2, Comment 14

As described in our response to Comment 1, we added an analysis of the SDT criterion [Appendix E, lines 1491–1541; Figure S8]. Because templates were estimated from signal-absent trials, the criterion determined the number of false alarms available for estimation. This did not account for the HVA results but may have contributed to the VMA of orientation gain and additive noise, which we now note in the Results [lines 249–252] and Discussion [lines 601–609].

## Reviewer 2, Comment 15

As described in our response to Comment 3, we replaced "sensitivity" and "selectivity" with "gain" and "width" here [lines 893–894] and throughout the manuscript.

## Reviewer 2, Comment 16

To test the reviewer's suggestion, we repeated the analyses after replacing the SD across all trials in Eq. 12 with the Pythagorean average of the SDs computed separately for signal-present and signal-absent trials. Because this changes the decision variable by a constant factor at each observer and location (median = 1.29, range = 1.01–1.54), the model did not need to be refitted: the templates, model predictions, likelihoods and model comparison are unchanged, and the noise parameters and criterion scale by the same factor. Our main conclusions held: neither additive nor shared noise differed across locations, and the HVA of contrast sensitivity remained correlated with the HVA of additive noise (ρ = −0.78, p = .003; originally ρ = −0.63, p = .036). The only change among the results in Figures 8C and 9 was that the location-level correlation between additive noise and contrast sensitivity became significant (r = −0.48, p = .031; originally r = −0.28, p = .23), further supporting the link between additive noise and performance. Because the conclusions did not change, we retained the original normalization in Eq. 12.

## Reviewer 2, Comment 17

We now state explicitly that the template set was used to estimate the template, the training set to fit the model parameters, and the test set to evaluate the fitted model [lines 991–993].
