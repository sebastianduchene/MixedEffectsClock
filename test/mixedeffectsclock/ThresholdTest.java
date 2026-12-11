package mixedeffectsclock;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import java.util.Collections;

import org.junit.Test;

import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.TreeParser;
import beast.base.inference.distribution.LogNormalDistributionModel;
import beast.base.inference.parameter.RealParameter;

/**
 * The TDRmix threshold (Lemey et al. 2026), Phase 2: the decay applies only to the parts
 * of a branch OLDER than an estimable threshold age.
 *
 * The same six-taxon ultrametric fixture as {@link TimeEffectTest}, root at height 3:
 *
 *     (((t1:1,t2:1):1,(t3:1,t4:1):1):1,(t5:2,t6:2):1)
 *
 *     branch           child h   parent h   midpoint
 *     t1..t4             0          1         0.5
 *     t5, t6             0          2         1.0
 *     t1,t2 / t3,t4      1          2         1.5
 *     t1,t2,t3,t4        2          3         2.5
 *     t5,t6              2          3         2.5
 *
 * The quantity under test is the branch-length average of max(age, threshold), which is
 * BEAST X's ContinuousBranchValueProvider.ConstrainedMidPoint. Most of these tests pin it
 * against an INDEPENDENT computation - numerical quadrature, or a literal transcription of
 * the BEAST X source - rather than against the closed form the implementation itself uses,
 * so that a mistake in the algebra cannot be self-confirming.
 */
public class ThresholdTest extends ClockTestBase {

    private static final double EPS = 1e-12;

    /** Builds a clock with a time effect and a TDRmix threshold. */
    private static MixedEffectsClockModel thresholdClock(TreeParser tree, String beta,
                                                         String clockRate, double tref,
                                                         RealParameter threshold) {
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        LogNormalDistributionModel d = meanOneLogNormal(new RealParameter("0.3"));
        MixedEffectsClockModel m = new MixedEffectsClockModel();
        m.initByName("tree", tree,
                     "rates", rates,
                     "clock.rate", new RealParameter(clockRate),
                     "coefficient", new RealParameter(beta),
                     "distr", d,
                     "clade", Collections.<CladeDesign>emptyList(),
                     "timeEffect", true,
                     "referenceTime", tref,
                     "timeThreshold", threshold);
        m.setID("clock");
        return m;
    }

    /** The same clock with no threshold at all, for comparison. */
    private static MixedEffectsClockModel plainClock(TreeParser tree, String beta,
                                                     String clockRate, double tref) {
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        LogNormalDistributionModel d = meanOneLogNormal(new RealParameter("0.3"));
        MixedEffectsClockModel m = new MixedEffectsClockModel();
        m.initByName("tree", tree,
                     "rates", rates,
                     "clock.rate", new RealParameter(clockRate),
                     "coefficient", new RealParameter(beta),
                     "distr", d,
                     "clade", Collections.<CladeDesign>emptyList(),
                     "timeEffect", true,
                     "referenceTime", tref);
        m.setID("clock");
        return m;
    }

    private Node branchAbove(TreeParser tree, String tips) {
        for (Node nd : tree.getNodesAsArray()) {
            if (!nd.isRoot() && branchLabel(nd).equals(tips)) {
                return nd;
            }
        }
        throw new IllegalArgumentException("no branch above " + tips);
    }

    private static final String[] ALL_BRANCHES = {
        "t1", "t2", "t3", "t4", "t5", "t6",
        "t1,t2", "t3,t4", "t1,t2,t3,t4", "t5,t6"
    };

    // ---------------------------------------------------------------------------------
    // Independent references
    // ---------------------------------------------------------------------------------

    /**
     * The branch average of max(age, b), by brute-force quadrature. Deliberately NOT the
     * closed form: this is the definition the closed form is supposed to implement.
     */
    private static double averageByQuadrature(double child, double parent, double b) {
        final int n = 2000000;
        final double dt = (parent - child) / n;
        double sum = 0.0;
        for (int i = 0; i < n; i++) {
            double t = child + (i + 0.5) * dt;     // midpoint rule
            sum += Math.max(t, b);
        }
        return sum / n;
    }

    /**
     * A literal transcription of BEAST X
     * ContinuousBranchValueProvider.ConstrainedMidPoint.getBranchValue, before the log.
     * Copied structurally from beast-mcmc 10.6.0-beta5 so that a divergence between the
     * two codebases shows up here rather than in a production run.
     */
    private static double beastXConstrainedMidPoint(double nodeHeight,
                                                    double parentNodeHeight,
                                                    double lowerBound) {
        if (parentNodeHeight < lowerBound) {
            return lowerBound;
        } else if (nodeHeight < lowerBound) {
            return (0.5 * parentNodeHeight * parentNodeHeight
                    + 0.5 * lowerBound * lowerBound
                    - lowerBound * nodeHeight) / (parentNodeHeight - nodeHeight);
        } else {
            return 0.5 * (nodeHeight + parentNodeHeight);
        }
    }

    // ---------------------------------------------------------------------------------
    // The three regimes
    // ---------------------------------------------------------------------------------

    @Test
    public void aBranchWhollyOlderThanTheThresholdKeepsItsPlainMidpoint() {
        TreeParser tree = tree();
        // b = 0.75 sits below the child height (1) of the t1,t2 and t3,t4 branches and
        // below the child height (2) of the two deepest branches.
        MixedEffectsClockModel m = thresholdClock(tree, "-0.621", "1.0e-4", 1.0,
                                                  new RealParameter("0.75"));
        for (String tips : new String[] {"t1,t2", "t3,t4", "t1,t2,t3,t4", "t5,t6"}) {
            Node nd = branchAbove(tree, tips);
            double midpoint = 0.5 * (nd.getHeight() + nd.getParent().getHeight());
            assertEquals("branch above " + tips + " is wholly older than the threshold",
                         Math.log(midpoint), m.getTimeCovariate(nd), EPS);
        }
    }

    @Test
    public void aBranchWhollyYoungerThanTheThresholdCollapsesOntoIt() {
        TreeParser tree = tree();
        final double b = 1.5;
        // The four tip branches t1..t4 run from height 0 to height 1, entirely below 1.5.
        MixedEffectsClockModel m = thresholdClock(tree, "-0.621", "1.0e-4", 1.0,
                                                  new RealParameter(String.valueOf(b)));
        for (String tips : new String[] {"t1", "t2", "t3", "t4"}) {
            Node nd = branchAbove(tree, tips);
            assertEquals("branch above " + tips + " is wholly younger than the threshold",
                         Math.log(b), m.getTimeCovariate(nd), EPS);
        }
    }

    @Test
    public void aStraddlingBranchGetsTheExactIntegralNotTheFlooredMidpoint() {
        TreeParser tree = tree();
        final double b = 0.75;
        MixedEffectsClockModel m = thresholdClock(tree, "-0.621", "1.0e-4", 1.0,
                                                  new RealParameter(String.valueOf(b)));
        // t1 runs 0 -> 1 and straddles b = 0.75; t5 runs 0 -> 2 and straddles it too.
        for (String tips : new String[] {"t1", "t2", "t3", "t4", "t5", "t6"}) {
            Node nd = branchAbove(tree, tips);
            double c = nd.getHeight(), p = nd.getParent().getHeight();
            assertTrue(tips + " should straddle the threshold for this test",
                       c < b && b < p);
            double quad = averageByQuadrature(c, p, b);
            assertEquals("branch above " + tips + " against quadrature",
                         Math.log(quad), m.getTimeCovariate(nd), 1e-9);

            // ...and it is NOT the floored midpoint, which is the tempting simplification.
            double flooredMidpoint = Math.max(0.5 * (c + p), b);
            assertTrue("the exact average must differ from the floored midpoint on a "
                       + "straddling branch (" + tips + ")",
                       Math.abs(quad - flooredMidpoint) > 1e-6);
        }
    }

    // ---------------------------------------------------------------------------------
    // Agreement with BEAST X, over the whole tree and a range of thresholds
    // ---------------------------------------------------------------------------------

    @Test
    public void everyBranchMatchesBeastXConstrainedMidPointAtEveryThreshold() {
        TreeParser tree = tree();
        RealParameter b = new RealParameter("0.5");
        MixedEffectsClockModel m = thresholdClock(tree, "-0.621", "1.0e-4", 1.0, b);

        // Thresholds spanning below the shallowest branch, through every node height,
        // to above the root.
        double[] thresholds = {0.0, 1e-6, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5,
                               3.0, 3.5, 10.0};
        for (double v : thresholds) {
            b.setValue(v);
            for (String tips : ALL_BRANCHES) {
                Node nd = branchAbove(tree, tips);
                double expected = beastXConstrainedMidPoint(
                        nd.getHeight(), nd.getParent().getHeight(), v);
                assertEquals("threshold " + v + ", branch above " + tips,
                             Math.log(expected), m.getTimeCovariate(nd), EPS);
            }
        }
    }

    @Test
    public void aZeroThresholdIsExactlyTheNoThresholdModel() {
        TreeParser tree = tree();
        MixedEffectsClockModel withZero = thresholdClock(tree, "-0.621", "1.0e-4", 1.5,
                                                         new RealParameter("0.0"));
        MixedEffectsClockModel without = plainClock(tree, "-0.621", "1.0e-4", 1.5);

        for (String tips : ALL_BRANCHES) {
            Node a = branchAbove(tree, tips);
            // Bit for bit: a threshold of zero must not perturb Phase 1 at all.
            assertEquals("covariate on " + tips,
                         Double.doubleToLongBits(without.getTimeCovariate(a)),
                         Double.doubleToLongBits(withZero.getTimeCovariate(a)));
            assertEquals("rate on " + tips,
                         Double.doubleToLongBits(without.getRateForBranch(a)),
                         Double.doubleToLongBits(withZero.getRateForBranch(a)));
        }
    }

    @Test
    public void aThresholdAboveTheRootFlattensTheClockCompletely() {
        TreeParser tree = tree();
        final double b = 10.0;       // the root is at height 3
        MixedEffectsClockModel m = thresholdClock(tree, "-0.621", "1.0e-4", 1.0,
                                                  new RealParameter(String.valueOf(b)));
        // Every branch lies entirely below the threshold, so every covariate is log(b)
        // and every branch gets the SAME rate: the decay has been switched off.
        double first = m.getRateForBranch(branchAbove(tree, ALL_BRANCHES[0]));
        for (String tips : ALL_BRANCHES) {
            Node nd = branchAbove(tree, tips);
            assertEquals("covariate on " + tips, Math.log(b),
                         m.getTimeCovariate(nd), EPS);
            assertEquals("rate on " + tips, first, m.getRateForBranch(nd), EPS);
        }
    }

    // ---------------------------------------------------------------------------------
    // Smoothness: the sampler needs this
    // ---------------------------------------------------------------------------------

    @Test
    public void theCovariateIsContinuousAsTheThresholdCrossesABranchEndpoint() {
        TreeParser tree = tree();
        RealParameter b = new RealParameter("1.0");
        MixedEffectsClockModel m = thresholdClock(tree, "-0.621", "1.0e-4", 1.0, b);
        Node nd = branchAbove(tree, "t1");            // runs 0 -> 1

        // Crossing the PARENT height (1.0), where the "wholly younger" and "straddling"
        // cases meet, and the CHILD height (0.0), where "straddling" meets "wholly older".
        for (double crossing : new double[] {1.0, 0.0}) {
            final double d = 1e-7;
            b.setValue(Math.max(crossing - d, 0.0));
            double below = m.getTimeCovariate(nd);
            b.setValue(crossing + d);
            double above = m.getTimeCovariate(nd);
            assertEquals("covariate jumps as the threshold crosses " + crossing,
                         below, above, 1e-6);
        }
    }

    @Test
    public void raisingTheThresholdRaisesEveryCovariateMonotonically() {
        TreeParser tree = tree();
        RealParameter b = new RealParameter("0.0");
        MixedEffectsClockModel m = thresholdClock(tree, "-0.621", "1.0e-4", 1.0, b);

        double[] previous = new double[ALL_BRANCHES.length];
        java.util.Arrays.fill(previous, Double.NEGATIVE_INFINITY);
        for (double v = 0.0; v <= 4.0; v += 0.1) {
            b.setValue(v);
            for (int i = 0; i < ALL_BRANCHES.length; i++) {
                double now = m.getTimeCovariate(branchAbove(tree, ALL_BRANCHES[i]));
                assertTrue("covariate on " + ALL_BRANCHES[i] + " fell when the threshold "
                           + "rose to " + v, now >= previous[i] - 1e-12);
                previous[i] = now;
            }
        }
    }

    @Test
    public void movingTheThresholdChangesTheRatesAndMarksTheClockDirty() {
        TreeParser tree = tree();
        RealParameter b = new RealParameter("0.75");
        MixedEffectsClockModel m = thresholdClock(tree, "-0.621", "1.0e-4", 1.0, b);
        Node nd = branchAbove(tree, "t1");

        double before = m.getRateForBranch(nd);
        b.setValue(2.0);
        double after = m.getRateForBranch(nd);
        assertTrue("the rate must respond to the threshold", Math.abs(before - after) > 0);
        // beta is negative, so a larger effective age means a slower branch.
        assertTrue("raising the threshold should slow a shallow branch", after < before);
    }

    // ---------------------------------------------------------------------------------
    // Rejections
    // ---------------------------------------------------------------------------------

    @Test
    public void aThresholdWithoutATimeEffectIsRejected() {
        TreeParser tree = tree();
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        try {
            MixedEffectsClockModel m = new MixedEffectsClockModel();
            m.setID("clock");
            m.initByName("tree", tree,
                         "rates", rates,
                         "clock.rate", new RealParameter("1.0e-4"),
                         "coefficient", new RealParameter("0.5"),
                         "distr", meanOneLogNormal(new RealParameter("0.3")),
                         "clade", Collections.singletonList(
                                 clade("c", 0, true, false, "t1", "t2")),
                         "timeThreshold", new RealParameter("0.75"));
            fail("a threshold with timeEffect=false should be rejected, not ignored");
        } catch (Exception e) {
            assertTrue("message should name timeThreshold, was: " + e.getMessage(),
                       e.getMessage().contains("timeThreshold"));
        }
    }

    @Test
    public void aNegativeThresholdIsRejected() {
        TreeParser tree = tree();
        RealParameter b = new RealParameter("-1.0");
        b.setLower(Double.NEGATIVE_INFINITY);
        try {
            thresholdClock(tree, "-0.621", "1.0e-4", 1.0, b);
            fail("a negative threshold age should be rejected");
        } catch (Exception e) {
            assertTrue("message should say it is an age, was: " + e.getMessage(),
                       e.getMessage().contains("age"));
        }
    }

    @Test
    public void theThresholdIsLowerBoundedAtZeroSoAnOperatorCannotGoNegative() {
        TreeParser tree = tree();
        RealParameter b = new RealParameter("0.75");
        b.setLower(Double.NEGATIVE_INFINITY);
        thresholdClock(tree, "-0.621", "1.0e-4", 1.0, b);
        assertEquals("the clock should have clamped the lower bound to 0",
                     0.0, b.getLower(), 0.0);
    }

    /**
     * A move on the threshold must mark the clock dirty.
     *
     * This is NOT redundant with the rate tests above. Those call getRateForBranch
     * directly, which always recomputes, so they pass even when requiresRecalculation
     * ignores the threshold entirely - a mutation that removes the threshold's dirty
     * check survives every other test in this class. Inside an MCMC that omission is
     * silent and serious: BEAST would keep the cached likelihood from before the move,
     * the proposal would be scored against the wrong density, and the chain would
     * converge to something that is not the posterior. The only symptom would be wrong
     * numbers.
     */
    @Test
    public void aMoveOnTheThresholdMarksTheClockDirty() {
        TreeParser tree = tree();
        RealParameter b = new RealParameter("0.75");
        // Built by hand rather than through thresholdClock(), because the test needs a
        // handle on the rates parameter in order to clean it (see below).
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        MixedEffectsClockModel m = new MixedEffectsClockModel();
        m.initByName("tree", tree,
                     "rates", rates,
                     "clock.rate", new RealParameter("1.0e-4"),
                     "coefficient", new RealParameter("-0.621"),
                     "distr", meanOneLogNormal(new RealParameter("0.3")),
                     "clade", Collections.<CladeDesign>emptyList(),
                     "timeEffect", true,
                     "referenceTime", 1.0,
                     "timeThreshold", b);
        m.setID("clock");

        m.getRateForBranch(branchAbove(tree, "t1"));
        m.store();
        // Outside a real MCMC no State ever cleans these, and a freshly built rates
        // parameter is born dirty - which makes the inherited requiresRecalculation
        // return true unconditionally and would render this test vacuous. Clean them by
        // hand so that a "true" below can ONLY have come from the threshold.
        rates.setSomethingIsDirty(false);
        b.setSomethingIsDirty(false);
        assertFalse("the test fixture must start clean, or this test proves nothing",
                    m.requiresRecalculation());

        b.setValue(1.5);
        assertTrue("setValue should have dirtied the threshold", b.somethingIsDirty());
        assertTrue("the clock must recalculate when the threshold moves",
                   m.requiresRecalculation());
    }

    @Test
    public void theAccessorsReportTheThreshold() {
        TreeParser tree = tree();
        RealParameter b = new RealParameter("0.75");
        MixedEffectsClockModel m = thresholdClock(tree, "-0.621", "1.0e-4", 1.0, b);
        assertTrue(m.hasTimeThreshold());
        assertEquals(0.75, m.getTimeThreshold(), EPS);
        b.setValue(1.25);
        assertEquals(1.25, m.getTimeThreshold(), EPS);

        assertFalse(plainClock(tree, "-0.621", "1.0e-4", 1.0).hasTimeThreshold());
    }
}
