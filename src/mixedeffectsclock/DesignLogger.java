package mixedeffectsclock;

import java.io.PrintStream;

import beast.base.core.BEASTObject;
import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.core.Loggable;
import beast.base.evolution.tree.Node;
import java.util.List;

/**
 * Logs how many branches load on each column of a mixed-effects clock design
 * matrix, plus how many carry the intercept alone. Column order follows the
 * coefficient vector.
 *
 * This exists to check a design against a known reference. The BEAST X runs in
 * this project wrote the same quantity as n_painted_X1..XK, so the columns here
 * are named to match.
 */
@Description("Per-column branch counts of a mixed-effects clock design matrix.")
public class DesignLogger extends BEASTObject implements Loggable {

    final public Input<MixedEffectsClockModel> clockInput = new Input<>("clock",
            "the mixed-effects clock whose design should be logged",
            Input.Validate.REQUIRED);

    final public Input<Boolean> validateInput = new Input<>("validate",
            "also recompute the design from scratch at every logged state and report "
          + "how many entries disagree with the cached one. Always 0 if the cache is "
          + "invalidated correctly; anything else means a stale design. Default false.",
            false);

    private MixedEffectsClockModel clock;
    private int columns;
    private boolean validate;
    private boolean timeEffect;
    private List<CladeDesign> clades;

    @Override
    public void initAndValidate() {
        clock = clockInput.get();
        // The cached design holds the CLADE columns only; the time column is continuous
        // and computed from the node heights, so it is reported separately below.
        columns = clock.getNumberOfCladeColumns();
        validate = validateInput.get();
        timeEffect = clock.hasTimeEffect();
        clades = clock.getClades();
    }

    @Override
    public void init(PrintStream out) {
        for (int c = 0; c < columns; c++) {
            out.print("nPainted.X" + (c + 1) + "\t");
        }
        out.print("nPainted.background\t");
        out.print("nPainted.multiple\t");
        // One indicator per clade, mirroring the monophyly(...) columns the BEAST X runs
        // in this project log and filter on. A column that is not monophyletic is not
        // painting what it was written to paint.
        for (CladeDesign c : clades) {
            out.print("monophyletic." + c.getID() + "\t");
        }
        if (timeEffect) {
            // The covariate range says whether referenceTime sits inside the branch
            // midpoint ages, and the realised rate range catches a mis-scaled
            // clock.rate immediately: under a time effect clock.rate is the rate AT
            // referenceTime, not the mean rate, and a prior written for the latter
            // puts every realised rate orders of magnitude out.
            out.print("timeEffect.minCovariate\t");
            out.print("timeEffect.maxCovariate\t");
            out.print("rate.min\t");
            out.print("rate.max\t");
        }
        if (validate) {
            out.print("design.staleEntries\t");
        }
    }

    @Override
    public void log(long sample, PrintStream out) {
        final boolean[][] design = clock.getDesign();
        final int root = clock.getTree().getRoot().getNr();

        int[] counts = new int[columns];
        int background = 0;
        int multiple = 0;

        for (int n = 0; n < design.length; n++) {
            if (n == root) {
                continue;               // the root has no branch
            }
            int hits = 0;
            for (int c = 0; c < columns; c++) {
                if (design[n][c]) {
                    counts[c]++;
                    hits++;
                }
            }
            if (hits == 0) {
                background++;
            } else if (hits > 1) {
                multiple++;             // should normally be zero
            }
        }

        for (int c = 0; c < columns; c++) {
            out.print(counts[c] + "\t");
        }
        out.print(background + "\t");
        out.print(multiple + "\t");
        for (CladeDesign c : clades) {
            out.print((clock.isMonophyletic(c) ? 1 : 0) + "\t");
        }

        if (timeEffect) {
            double minCov = Double.POSITIVE_INFINITY, maxCov = Double.NEGATIVE_INFINITY;
            double minRate = Double.POSITIVE_INFINITY, maxRate = Double.NEGATIVE_INFINITY;
            for (Node n : clock.getTree().getNodesAsArray()) {
                if (n.isRoot()) {
                    continue;
                }
                double cov = clock.getTimeCovariate(n);
                minCov = Math.min(minCov, cov);
                maxCov = Math.max(maxCov, cov);
                double r = clock.getRateForBranch(n);
                minRate = Math.min(minRate, r);
                maxRate = Math.max(maxRate, r);
            }
            out.print(minCov + "\t");
            out.print(maxCov + "\t");
            out.print(minRate + "\t");
            out.print(maxRate + "\t");
        }

        if (validate) {
            // Per-column branch counts cannot detect a stale design: if the cache is
            // not rebuilt after a topology move the same entries stay marked and the
            // counts are unchanged, merely attached to the wrong branches. Comparing
            // against a freshly computed design does detect it.
            final boolean[][] fresh = clock.computeDesign();
            int stale = 0;
            for (int n = 0; n < design.length; n++) {
                for (int c = 0; c < columns; c++) {
                    if (design[n][c] != fresh[n][c]) {
                        stale++;
                    }
                }
            }
            out.print(stale + "\t");
        }
    }

    @Override
    public void close(PrintStream out) { }
}
