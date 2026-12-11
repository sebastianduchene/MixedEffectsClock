package mixedeffectsclock;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import java.util.LinkedHashMap;
import java.util.Map;
import java.util.TreeSet;
import java.util.Set;

import org.junit.Test;

import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.TreeParser;

/**
 * The design matrix: which branches load on which column.
 *
 * These assert the exact SET of branches per column, identified by the tips below each
 * branch, not the counts. Counts are the obvious thing to assert and they are too weak: a
 * design attached to entirely the wrong branches has identical counts. This is the only
 * place in the package where a silent wrong answer can originate.
 */
public class DesignMatrixTest extends ClockTestBase {

    /** column index -> the branches it marks, each named by the tips below it. */
    private Map<Integer, Set<String>> columnsOf(MixedEffectsClockModel m, TreeParser tree) {
        boolean[][] design = m.getDesign();
        Map<Integer, Set<String>> out = new LinkedHashMap<>();
        for (int c = 0; c < m.getNumberOfColumns(); c++) {
            out.put(c, new TreeSet<>());
        }
        for (Node nd : tree.getNodesAsArray()) {
            if (nd.isRoot()) {
                continue;
            }
            for (int c = 0; c < m.getNumberOfColumns(); c++) {
                if (design[nd.getNr()][c]) {
                    out.get(c).add(branchLabel(nd));
                }
            }
        }
        return out;
    }

    @Test
    public void includeStemMarksTheCladeAndItsStem() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0", "1.0",
                clade("A", 0, true, false, "t1", "t2"));
        Set<String> got = columnsOf(m, tree).get(0);
        assertEquals("t1 and t2 plus the branch above their ancestor",
                     new TreeSet<>(java.util.Arrays.asList("t1", "t2", "t1,t2")), got);
    }

    @Test
    public void withoutStemTheCladesOwnBranchIsLeftOut() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0", "1.0",
                clade("B", 0, false, false, "t3", "t4"));
        assertEquals(new TreeSet<>(java.util.Arrays.asList("t3", "t4")),
                     columnsOf(m, tree).get(0));
    }

    /**
     * excludeClade with includeStem marks the stem alone, because includeTerminal
     * defaults to !excludeClade. Between e61c649 and the fix the default was a
     * constant true, which silently repainted the tip branches of every such clade.
     */
    @Test
    public void excludeCladeMarksTheStemAlone() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0", "1.0",
                clade("C", 0, true, true, "t5", "t6"));
        assertEquals(new TreeSet<>(java.util.Collections.singletonList("t5,t6")),
                     columnsOf(m, tree).get(0));
    }

    /** Asking for the tips explicitly is the third combination e61c649 added. */
    @Test
    public void excludeCladeWithExplicitTerminalsMarksStemAndTips() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0", "1.0",
                clade("C", 0, true, true, true, "t5", "t6"));
        assertEquals(new TreeSet<>(java.util.Arrays.asList("t5", "t6", "t5,t6")),
                     columnsOf(m, tree).get(0));
    }

    /**
     * excludeClade on a clade that actually HAS internal branches. Every other
     * excludeClade test here uses a two-taxon clade, whose MRCA has only leaf
     * children, so internal-vs-terminal is indistinguishable and a build that
     * ignored the flag entirely would still pass. This is the test that notices.
     */
    @Test
    public void excludeCladeDropsTheInternalBranchesOfALargerClade() {
        TreeParser tree = tree();
        MixedEffectsClockModel keep = clock(tree, "0.0", "1.0",
                clade("all4", 0, false, false, "t1", "t2", "t3", "t4"));
        assertEquals("internals and terminals",
                     new TreeSet<>(java.util.Arrays.asList(
                             "t1", "t2", "t3", "t4", "t1,t2", "t3,t4")),
                     columnsOf(keep, tree).get(0));

        TreeParser tree2 = tree();
        MixedEffectsClockModel drop = clock(tree2, "0.0", "1.0",
                clade("all4", 0, false, true, true, "t1", "t2", "t3", "t4"));
        assertEquals("terminals only: t1,t2 and t3,t4 are internal and must go",
                     new TreeSet<>(java.util.Arrays.asList("t1", "t2", "t3", "t4")),
                     columnsOf(drop, tree2).get(0));
    }

    /**
     * The Steiner walk must not descend into a subtree holding none of the named
     * taxa. {t1,t2,t5} spans the root, and the (t3,t4) subtree is taxon-free: it
     * must be left alone. Without this, a build that always descended would pass
     * every other test in this file.
     */
    @Test
    public void theSteinerWalkSkipsTaxonFreeSubtrees() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0", "1.0",
                clade("spanning", 0, false, false, "t1", "t2", "t5"));
        assertEquals("the t3,t4 subtree carries none of the taxa and stays unpainted",
                     new TreeSet<>(java.util.Arrays.asList(
                             "t1", "t2", "t5", "t1,t2", "t1,t2,t3,t4", "t5,t6")),
                     columnsOf(m, tree).get(0));
    }

    /** The same thing written out explicitly, which must agree with the default. */
    @Test
    public void excludeCladeWithExplicitFalseTerminalsMarksTheStemAlone() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0", "1.0",
                clade("C", 0, true, true, false, "t5", "t6"));
        assertEquals(new TreeSet<>(java.util.Collections.singletonList("t5,t6")),
                     columnsOf(m, tree).get(0));
    }

    @Test
    public void twoCladesMaySharaOneCoefficient() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0", "1.0",
                clade("A", 0, true, false, "t1", "t2"),
                clade("C", 0, true, true, "t5", "t6"));
        assertEquals(1, m.getNumberOfColumns());
        assertEquals(new TreeSet<>(java.util.Arrays.asList("t1", "t2", "t1,t2", "t5,t6")),
                     columnsOf(m, tree).get(0));
    }

    @Test
    public void disjointCladesDoNotOverlap() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0 0.0", "1.0",
                clade("A", 0, true, false, "t1", "t2"),
                clade("B", 1, false, false, "t3", "t4"));
        boolean[][] d = m.getDesign();
        for (Node nd : tree.getNodesAsArray()) {
            if (nd.isRoot()) continue;
            int hits = 0;
            for (int c = 0; c < 2; c++) if (d[nd.getNr()][c]) hits++;
            assertTrue("branch " + branchLabel(nd) + " is in " + hits + " columns", hits <= 1);
        }
    }

    /**
     * Without monophyly the column paints the STEINER SUBTREE connecting the named taxa,
     * not the whole subtree under their ancestor. Changed in b893beb; before that it
     * swallowed t2 and t4 as well. Still not what anyone wants - constrain the clade -
     * but the test pins the behaviour so a future change is noticed.
     */
    @Test
    public void aNonMonophyleticCladePaintsOnlyTheConnectingPaths() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0", "1.0",
                clade("scattered", 0, false, false, "t1", "t3"));
        Set<String> got = columnsOf(m, tree).get(0);
        assertEquals("only the paths from the t1/t3 ancestor down to t1 and t3",
                     new TreeSet<>(java.util.Arrays.asList(
                             "t1", "t3", "t1,t2", "t3,t4")), got);
        assertTrue("and it is correctly reported as not monophyletic",
                   !m.isMonophyletic(m.getClades().get(0)));
    }

    @Test
    public void everyBranchIsAccountedFor() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0 0.0 0.0", "1.0",
                clade("A", 0, true, false, "t1", "t2"),
                clade("B", 1, false, false, "t3", "t4"),
                clade("C", 2, true, true, "t5", "t6"));
        Map<Integer, Set<String>> cols = columnsOf(m, tree);
        assertEquals(3, cols.get(0).size());
        assertEquals(2, cols.get(1).size());
        assertEquals("the stem alone: includeTerminal defaults to !excludeClade",
                     1, cols.get(2).size());
        int branches = tree.getNodeCount() - 1;
        assertEquals("6 taxa give 2n-2 branches", 10, branches);
    }

    @Test
    public void aCoefficientDimensionMismatchIsRejected() {
        try {
            clock(tree(), "0.0", "1.0",
                  clade("A", 0, true, false, "t1", "t2"),
                  clade("B", 1, false, false, "t3", "t4"));
            fail("a 1-dimensional coefficient with two design columns should be rejected");
        } catch (RuntimeException expected) {
            assertTrue(expected.getMessage() == null
                       || expected.getMessage().contains("coefficient")
                       || expected.getCause() != null);
        }
    }

    /**
     * excludeClade without includeStem selects nothing once includeTerminal follows
     * !excludeClade, so it is rejected. This is the pre-e61c649 contract.
     */
    @Test
    public void excludeCladeWithoutIncludeStemIsRejected() {
        try {
            clade("bad", 0, false, true, "t1", "t2");
            fail("excludeClade without includeStem marks nothing and should be rejected");
        } catch (RuntimeException expected) {
            // expected
        }
    }

    @Test
    public void aCladeThatSelectsNoBranchAtAllIsRejected() {
        try {
            clade("bad", 0, false, true, false, "t1", "t2");
            fail("no stem, no internals and no terminals selects nothing");
        } catch (RuntimeException expected) {
            // expected
        }
    }

    /** Tips without stem or internals, asked for explicitly, is legal. */
    @Test
    public void terminalsOnlyIsLegalWhenAskedForExplicitly() {
        TreeParser tree = tree();
        MixedEffectsClockModel m = clock(tree, "0.0", "1.0",
                clade("tipsOnly", 0, false, true, true, "t1", "t2"));
        assertEquals(new TreeSet<>(java.util.Arrays.asList("t1", "t2")),
                     columnsOf(m, tree).get(0));
    }
}
