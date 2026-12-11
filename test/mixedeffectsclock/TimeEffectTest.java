package mixedeffectsclock;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import java.util.Arrays;
import java.util.Collections;

import org.junit.Test;

import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.TreeParser;
import beast.base.inference.distribution.LogNormalDistributionModel;
import beast.base.inference.parameter.RealParameter;

/**
 * The time-dependent rate effect (Lemey et al. 2026), Phase 1: a FIXED decay exponent.
 *
 * The six-taxon fixture is ultrametric with the root at height 3, so every branch
 * midpoint age is known exactly and the expected rate can be written down by hand:
 *
 *     (((t1:1,t2:1):1,(t3:1,t4:1):1):1,(t5:2,t6:2):1)
 *
 *     branch        child h   parent h   midpoint
 *     t1..t4          0          1         0.5
 *     t5, t6          0          2         1.0
 *     t1,t2 / t3,t4   1          2         1.5
 *     t1..t4 / t5,t6  2          3         2.5
 *
 * Under r_i = clock.rate * (t_i / t_ref)^beta_t * exp(eps_i), with every eps_i set to
 * zero by giving every branch a rate multiplier of one, the rate is a pure power law.
 */
public class TimeEffectTest extends ClockTestBase {

    private static final double EPS = 1e-12;

    /** Builds a clock with a time effect, and optionally clade columns too. */
    private static MixedEffectsClockModel timeClock(TreeParser tree, String coefficients,
                                                    String clockRate, double referenceTime,
                                                    CladeDesign... clades) {
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        LogNormalDistributionModel d = meanOneLogNormal(new RealParameter("0.3"));
        MixedEffectsClockModel m = new MixedEffectsClockModel();
        m.initByName("tree", tree,
                     "rates", rates,
                     "clock.rate", new RealParameter(clockRate),
                     "coefficient", new RealParameter(coefficients),
                     "distr", d,
                     "clade", clades.length == 0
                              ? Collections.<CladeDesign>emptyList()
                              : Arrays.asList(clades),
                     "timeEffect", true,
                     "referenceTime", referenceTime);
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

    /** Midpoint ages of the fixture, by hand. */
    private static double expectedMidpoint(String tips) {
        switch (tips) {
            case "t1": case "t2": case "t3": case "t4": return 0.5;
            case "t5": case "t6":                       return 1.0;
            case "t1,t2": case "t3,t4":                 return 1.5;
            case "t1,t2,t3,t4":                         return 2.5;
            case "t5,t6":                               return 2.5;
            default: throw new IllegalArgumentException(tips);
        }
    }

    private static final String[] ALL_BRANCHES = {
        "t1", "t2", "t3", "t4", "t5", "t6",
        "t1,t2", "t3,t4", "t1,t2,t3,t4", "t5,t6"
    };

    @Test
    public void covariateIsLogMidpointOverReferenceTime() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = timeClock(tree, "-0.621", "1.0e-4", 1.0);

        for (String tips : ALL_BRANCHES) {
            Node nd = branchAbove(tree, tips);
            double expected = Math.log(expectedMidpoint(tips) / 1.0);
            assertEquals("covariate on branch above " + tips,
                         expected, m.getTimeCovariate(nd), EPS);
        }
    }

    @Test
    public void rateIsAPurePowerLawOfMidpointAge() {
        TreeParser tree = tree();
        final double beta = -0.621;      // the Lemey et al. informative-prior mean
        final double tref = 1.5;
        final double clockRate = 2.0e-4;
        MixedEffectsClockModel m = timeClock(tree, String.valueOf(beta),
                                             String.valueOf(clockRate), tref);

        for (String tips : ALL_BRANCHES) {
            Node nd = branchAbove(tree, tips);
            double expected = clockRate * Math.pow(expectedMidpoint(tips) / tref, beta);
            assertEquals("rate on branch above " + tips,
                         expected, m.getRateForBranch(nd), expected * 1e-12);
        }
    }

    /** The whole point of referenceTime: clock.rate is the rate AT referenceTime. */
    @Test
    public void clockRateIsTheRateAtReferenceTime() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = timeClock(tree, "-0.621", "7.5e-5", 1.5);
        // the branch above t1,t2 has midpoint exactly 1.5
        Node nd = branchAbove(tree, "t1,t2");
        assertEquals(7.5e-5, m.getRateForBranch(nd), 7.5e-5 * 1e-12);
        assertEquals(0.0, m.getTimeCovariate(nd), EPS);
    }

    /** A negative exponent must make OLD branches SLOW. This is the sign convention. */
    @Test
    public void negativeExponentSlowsDeepBranches() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = timeClock(tree, "-0.621", "1.0e-4", 1.5);
        double shallow = m.getRateForBranch(branchAbove(tree, "t1"));        // mid 0.5
        double deep    = m.getRateForBranch(branchAbove(tree, "t1,t2,t3,t4"));  // mid 2.5
        assertTrue("a negative exponent must make the deep branch slower, got shallow="
                   + shallow + " deep=" + deep, deep < shallow);
        // and by exactly the power-law factor
        assertEquals(Math.pow(0.5 / 2.5, -0.621), shallow / deep, 1e-10);
    }

    /** Clade columns and the time column must compose, with time always LAST. */
    @Test
    public void cladeAndTimeEffectsCompose() {
        TreeParser tree = tree();
        final double fold = Math.log(2.0);   // clade column 0: twofold faster
        final double beta = -0.5;
        final double tref = 1.0;
        final double clockRate = 1.0e-4;
        // clade {t1,t2} with its stem: branches t1, t2 and the branch above t1,t2
        MixedEffectsClockModel m = timeClock(tree, fold + " " + beta,
                String.valueOf(clockRate), tref,
                clade("fast", 0, true, false, "t1", "t2"));

        assertEquals("time column must be the last one", 1, m.getTimeColumn());
        assertEquals(1, m.getNumberOfCladeColumns());
        assertEquals(2, m.getNumberOfColumns());

        for (String tips : ALL_BRANCHES) {
            Node nd = branchAbove(tree, tips);
            boolean inClade = tips.equals("t1") || tips.equals("t2") || tips.equals("t1,t2");
            double expected = clockRate
                    * (inClade ? 2.0 : 1.0)
                    * Math.pow(expectedMidpoint(tips) / tref, beta);
            assertEquals("rate on branch above " + tips,
                         expected, m.getRateForBranch(nd), expected * 1e-12);
        }
    }

    /**
     * The rate must track a height-only move. The clade design does not change when
     * only heights move, so if the subclass ever stopped recomputing on a non-topology
     * change the clade columns would still look right while every time-dependent rate
     * was stale.
     */
    @Test
    public void rateFollowsAHeightOnlyChange() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = timeClock(tree, "-0.621", "1.0e-4", 1.5);

        Node parent = branchAbove(tree, "t1,t2");     // t1's parent, at height 1
        Node t1 = branchAbove(tree, "t1");
        double before = m.getRateForBranch(t1);
        assertEquals(1.0e-4 * Math.pow(0.5 / 1.5, -0.621), before, before * 1e-12);

        parent.setHeight(0.8);                        // t1's midpoint 0.5 -> 0.4
        m.requiresRecalculation();
        double after = m.getRateForBranch(t1);

        double expected = 1.0e-4 * Math.pow(0.4 / 1.5, -0.621);
        assertEquals(expected, after, expected * 1e-12);
        assertTrue("a shallower midpoint under a negative exponent must be faster",
                   after > before);
    }

    /**
     * beta_t = 0 must give EXACTLY the parent class's rates, bit for bit. This is the
     * control an imposed-decay sensitivity analysis rests on: the beta_t = 0 arm has to
     * be the same model as the plain relaxed clock, or the whole grid is measured
     * against the wrong baseline.
     *
     * Note that an MCMC chain under the two will still diverge after a few thousand
     * states. The subclass reinstates a tree-dirty check that UCRelaxedClockModel has
     * commented out, so the likelihood is recomputed from scratch where the parent
     * would have reused cached partials; that is a 1-ulp difference, and a chaotic
     * sampler amplifies it. The target density, which is what this test pins, is
     * identical.
     */
    @Test
    public void aZeroCoefficientGivesExactlyThePlainRelaxedClockRates() {
        TreeParser tree = tree();
        int branches = tree.getNodeCount() - 1;

        RealParameter ratesA = new RealParameter("1.0");
        ratesA.setDimension(branches);
        RealParameter ratesB = new RealParameter("1.0");
        ratesB.setDimension(branches);
        // a non-trivial rate vector, so this is not a test about all-ones
        for (int i = 0; i < branches; i++) {
            double v = 0.5 + 0.17 * i;
            ratesA.setValue(i, v);
            ratesB.setValue(i, v);
        }

        beast.base.evolution.branchratemodel.UCRelaxedClockModel plain =
                new beast.base.evolution.branchratemodel.UCRelaxedClockModel();
        plain.initByName("tree", tree, "rates", ratesA,
                         "clock.rate", new RealParameter("6.55e-6"),
                         "distr", meanOneLogNormal(new RealParameter("0.3")),
                         "normalize", false);

        MixedEffectsClockModel tdr = new MixedEffectsClockModel();
        tdr.initByName("tree", tree, "rates", ratesB,
                       "clock.rate", new RealParameter("6.55e-6"),
                       "coefficient", new RealParameter("0.0"),
                       "distr", meanOneLogNormal(new RealParameter("0.3")),
                       "clade", Collections.<CladeDesign>emptyList(),
                       "timeEffect", true, "referenceTime", 2000.0);
        tdr.setID("tdr");

        for (String tips : ALL_BRANCHES) {
            Node a = branchAbove(tree, tips);
            double want = plain.getRateForBranch(a);
            double got = tdr.getRateForBranch(a);
            assertEquals("branch above " + tips + " must match bit for bit",
                         Double.doubleToLongBits(want), Double.doubleToLongBits(got));
        }
    }

    @Test
    public void referenceTimeIsRequiredWhenTheTimeEffectIsOn() {
        TreeParser tree = tree();
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        MixedEffectsClockModel m = new MixedEffectsClockModel();
        try {
            m.initByName("tree", tree, "rates", rates,
                         "clock.rate", new RealParameter("1.0e-4"),
                         "coefficient", new RealParameter("-0.621"),
                         "distr", meanOneLogNormal(new RealParameter("0.3")),
                         "clade", Collections.<CladeDesign>emptyList(),
                         "timeEffect", true);
            fail("expected a complaint about the missing referenceTime");
        } catch (Exception e) {
            assertTrue("message should name referenceTime, got: " + e.getMessage(),
                       e.getMessage().contains("referenceTime"));
        }
    }

    @Test
    public void referenceTimeWithoutTheTimeEffectIsRejected() {
        TreeParser tree = tree();
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        MixedEffectsClockModel m = new MixedEffectsClockModel();
        try {
            m.initByName("tree", tree, "rates", rates,
                         "clock.rate", new RealParameter("1.0e-4"),
                         "coefficient", new RealParameter("0.0"),
                         "distr", meanOneLogNormal(new RealParameter("0.3")),
                         "clade", Arrays.asList(clade("c", 0, true, false, "t1", "t2")),
                         "referenceTime", 1.5);
            fail("expected a complaint about referenceTime being ignored");
        } catch (Exception e) {
            assertTrue("message should name referenceTime, got: " + e.getMessage(),
                       e.getMessage().contains("referenceTime"));
        }
    }

    /** The time column adds exactly one to the required coefficient dimension. */
    @Test
    public void coefficientDimensionMustCountTheTimeColumn() {
        TreeParser tree = tree();
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        MixedEffectsClockModel m = new MixedEffectsClockModel();
        try {
            m.initByName("tree", tree, "rates", rates,
                         "clock.rate", new RealParameter("1.0e-4"),
                         "coefficient", new RealParameter("0.0"),   // 1, needs 2
                         "distr", meanOneLogNormal(new RealParameter("0.3")),
                         "clade", Arrays.asList(clade("c", 0, true, false, "t1", "t2")),
                         "timeEffect", true, "referenceTime", 1.5);
            fail("expected a dimension complaint");
        } catch (Exception e) {
            assertTrue("message should mention the dimension, got: " + e.getMessage(),
                       e.getMessage().contains("dimension"));
        }
    }

    /** No clades and no time effect is a plain relaxed clock, and should say so. */
    @Test
    public void noFixedEffectsAtAllIsRejected() {
        TreeParser tree = tree();
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        MixedEffectsClockModel m = new MixedEffectsClockModel();
        try {
            m.initByName("tree", tree, "rates", rates,
                         "clock.rate", new RealParameter("1.0e-4"),
                         "coefficient", new RealParameter("0.0"),
                         "distr", meanOneLogNormal(new RealParameter("0.3")),
                         "clade", Collections.<CladeDesign>emptyList());
            fail("expected a complaint about having no fixed effects");
        } catch (Exception e) {
            assertTrue("message should mention the missing effects, got: " + e.getMessage(),
                       e.getMessage().contains("no fixed effects"));
        }
    }

    /** A zero-length branch at the present must fail loudly, not return -Inf. */
    @Test
    public void zeroMidpointIsRejectedUnlessFloored() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = timeClock(tree, "-0.621", "1.0e-4", 1.5);
        Node t1 = branchAbove(tree, "t1");
        t1.getParent().setHeight(0.0);         // t1 and its parent both at the present
        t1.setHeight(0.0);
        try {
            m.getTimeCovariate(t1);
            fail("expected a complaint about a zero midpoint age");
        } catch (IllegalArgumentException e) {
            assertTrue("message should name timeFloor, got: " + e.getMessage(),
                       e.getMessage().contains("timeFloor"));
        }
    }

    @Test
    public void timeFloorGuardsTheZeroMidpoint() {
        TreeParser tree = tree();
        int branches = tree.getNodeCount() - 1;
        RealParameter rates = new RealParameter("1.0");
        rates.setDimension(branches);
        MixedEffectsClockModel m = new MixedEffectsClockModel();
        m.initByName("tree", tree, "rates", rates,
                     "clock.rate", new RealParameter("1.0e-4"),
                     "coefficient", new RealParameter("-0.621"),
                     "distr", meanOneLogNormal(new RealParameter("0.3")),
                     "clade", Collections.<CladeDesign>emptyList(),
                     "timeEffect", true, "referenceTime", 1.5, "timeFloor", 0.25);
        m.setID("clock");

        Node t1 = branchAbove(tree, "t1");
        t1.getParent().setHeight(0.0);
        t1.setHeight(0.0);
        // floored to 0.25, so the covariate is log(0.25/1.5), finite
        double cov = m.getTimeCovariate(t1);
        assertEquals(Math.log(0.25 / 1.5), cov, EPS);
        assertFalse(Double.isInfinite(cov));
    }
}
