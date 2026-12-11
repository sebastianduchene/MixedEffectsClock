package mixedeffectsclock;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;

import beast.base.core.Description;
import beast.base.core.Log;
import beast.base.core.Input;
import beast.base.evolution.branchratemodel.UCRelaxedClockModel;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeUtils;
import beast.base.inference.parameter.RealParameter;

/**
 * Mixed-effects molecular clock, Bletsa et al. 2019 Equation 1:
 *
 *     log r_i = beta_0 + sum_k X_ik beta_k + eps_i,   eps_i ~ Normal(0, sigma^2)
 *
 * The random-effect half is inherited from UCRelaxedClockModel: clock.rate carries
 * exp(beta_0) and the branch multipliers carry exp(eps_i), drawn from a lognormal
 * pinned to mean one in real space. The dispersion of that lognormal is the
 * LOG-SCALE standard deviation, which is the published sigma. Do NOT confuse it
 * with BEAST X's branchRates.scale, which is a real-space coefficient of
 * variation; see MIXED_EFFECTS_BEAST2_PLAN.md for the conversion.
 *
 * All this class adds is the fixed-effect factor exp(sum_k X_ik beta_k).
 *
 * TIME-DEPENDENT RATES (timeEffect="true"). Lemey et al. 2026 add time-dependence to
 * the same equation as one more fixed effect, whose covariate is the time at the
 * midpoint of branch i rather than a 0/1 clade indicator. With the covariate centred
 * on a reference time t_ref the branch rate becomes
 *
 *     r_i = clock.rate * (t_i / t_ref)^beta_t * exp(eps_i)
 *
 * so beta_t is the exponent of a power-law rate decay and is expected to be NEGATIVE.
 * The time column is always the LAST column of the coefficient vector.
 *
 * WHY referenceTime IS REQUIRED. Without centring, the covariate is log(t_i) and
 * clock.rate silently becomes the rate at t = 1 time unit, which for a tree tens of
 * thousands of years deep is orders of magnitude away from any realised branch rate.
 * Every prior written for clock.rate under a clade-only design would then be wrong.
 * Centring keeps clock.rate meaning "the rate of a branch whose midpoint is at
 * t_ref", and it decorrelates beta_0 from beta_t, which the sampler needs.
 *
 * STATUS 2026-12-11: the clade design matrix reproduces the BEAST X reference counts
 * and stays correct under a moving topology. The time effect is PHASE 1: validated
 * for a FIXED beta_t (estimate="false"), which is what an imposed-decay sensitivity
 * analysis needs. Estimating beta_t is not yet validated - it is correlated with both
 * clock.rate and the tree height, and Lemey et al. needed joint HMC over rates and
 * node heights to sample it. See README.md.
 */
@Description("Mixed-effects relaxed clock: a background rate and per-branch random "
        + "effects from the uncorrelated relaxed clock, times a fixed-effect factor "
        + "built from a clade design matrix (Bletsa et al. 2019), optionally including "
        + "a time-dependent rate decay on branch midpoint age (Lemey et al. 2026).")
public class MixedEffectsClockModel extends UCRelaxedClockModel {

    final public Input<RealParameter> coefficientInput = new Input<>("coefficient",
            "fixed-effect coefficients beta_k on the LOG scale, one per design column. "
          + "Unbounded: a negative value is a rate decrease. The intercept beta_0 is "
          + "NOT here, it is carried by clock.rate as exp(beta_0).",
            Input.Validate.REQUIRED);

    final public Input<List<CladeDesign>> cladeInput = new Input<>("clade",
            "clade design elements, one or more per coefficient. May be empty when "
          + "timeEffect=\"true\", giving a clock whose only fixed effect is the decay.",
            new ArrayList<>());

    final public Input<Boolean> timeEffectInput = new Input<>("timeEffect",
            "add a time-dependent rate decay as the LAST design column. Its covariate "
          + "is log(t_i / referenceTime), where t_i is the midpoint age of branch i, so "
          + "its coefficient is a power-law exponent and is normally negative. "
          + "Default false.", false);

    final public Input<Double> referenceTimeInput = new Input<>("referenceTime",
            "the age at which clock.rate is the branch rate, in the time units of the "
          + "tree. REQUIRED when timeEffect=\"true\": it centres the covariate so that "
          + "clock.rate keeps an interpretable scale and stays decorrelated from the "
          + "decay coefficient. Pick a value in the middle of the branch midpoint ages, "
          + "not 1.");

    final public Input<Double> timeFloorInput = new Input<>("timeFloor",
            "branch ages below this are treated as equal to it, in the time units of "
          + "the tree. A NUMERICAL GUARD against log(0) on a zero-length branch at the "
          + "present, nothing more. For the Lemey et al. threshold below which no decay "
          + "applies, use timeThreshold, which is a different quantity and a different "
          + "formula. Default 0, meaning no floor.", 0.0);

    final public Input<RealParameter> timeThresholdInput = new Input<>("timeThreshold",
            "the Lemey et al. 2026 TDRmix threshold: the decay applies only to parts of "
          + "a branch OLDER than this age. Optional; omit it for a decay that applies at "
          + "every age. Estimable - give a <parameter> with estimate=\"true\", a prior "
          + "and an operator. With it the covariate is the branch-length average of "
          + "max(age, threshold) rather than the branch midpoint, so a branch straddling "
          + "the threshold is handled exactly rather than snapped to one side; this is "
          + "BEAST X's ConstrainedMidPoint and is NOT the same as flooring the midpoint. "
          + "Note that Lemey et al. could not estimate it under a vague prior and used "
          + "Normal(187.5, 60) yr from Ghafari et al. 2021.");

    private RealParameter coefficient;
    private Tree tree;
    private List<CladeDesign> clades;

    /** Number of clade design columns; the time column, when present, follows them. */
    private int cladeColumns;
    /** Index of the time column in the coefficient vector, or -1 when absent. */
    private int timeColumn = -1;
    private double referenceTime = Double.NaN;
    private double logReferenceTime = Double.NaN;
    private double timeFloor = 0.0;
    /** The TDRmix threshold, or null when the decay applies at every age. */
    private RealParameter timeThreshold;

    /** design[nodeNr][k] = true when branch nodeNr loads on coefficient k. */
    private boolean[][] design;
    private boolean[][] storedDesign;
    // volatile: getRateForBranch uses double-checked locking on this flag, and the
    // threaded tree likelihood calls it from several threads. Without volatile a
    // thread can see designKnown=true before the design array is visible to it.
    private volatile boolean designKnown = false;
    private boolean monophylyChecked = false;

    @Override
    public void initAndValidate() {
        super.initAndValidate();

        coefficient = coefficientInput.get();
        tree        = treeInput.get();
        clades      = cladeInput.get();

        // Normalising the inherited rates to mean one would be undone by the
        // fixed-effect factor applied afterwards, so the combination is not meaningful.
        if (normalizeInput.get()) {
            throw new IllegalArgumentException(getID()
                    + ": normalize=\"true\" is not supported; the fixed effect is applied "
                    + "after normalisation and would break it.");
        }

        int maxCategory = -1;
        for (CladeDesign c : clades) {
            maxCategory = Math.max(maxCategory, c.getCategory());
        }
        cladeColumns = maxCategory + 1;

        final boolean timeEffect = timeEffectInput.get();
        timeColumn = timeEffect ? cladeColumns : -1;
        final int columns = cladeColumns + (timeEffect ? 1 : 0);

        if (columns == 0) {
            throw new IllegalArgumentException(getID() + ": no fixed effects at all. "
                    + "Give at least one clade, or timeEffect=\"true\", otherwise this "
                    + "is a plain uncorrelated relaxed clock and should be declared as "
                    + "one.");
        }
        if (coefficient.getDimension() != columns) {
            throw new IllegalArgumentException(getID() + ": coefficient has dimension "
                    + coefficient.getDimension() + " but the design uses " + columns
                    + " columns (" + cladeColumns + " clade"
                    + (timeEffect ? " + 1 time" : "") + "). The time column, when "
                    + "present, is always the last one.");
        }

        timeFloor = timeFloorInput.get();
        if (timeFloor < 0.0) {
            throw new IllegalArgumentException(getID() + ": timeFloor must be >= 0.");
        }

        timeThreshold = timeThresholdInput.get();
        if (timeThreshold != null) {
            if (!timeEffect) {
                throw new IllegalArgumentException(getID() + ": timeThreshold was given "
                        + "but timeEffect is false, so there is no decay for it to "
                        + "threshold. Set timeEffect=\"true\" or remove timeThreshold.");
            }
            if (timeThreshold.getDimension() != 1) {
                throw new IllegalArgumentException(getID() + ": timeThreshold must have "
                        + "dimension 1, got " + timeThreshold.getDimension() + ".");
            }
            // A threshold of 0 is the no-threshold model, which is legal; a negative one
            // is not an age. The parameter is estimated, so bound it rather than trusting
            // the starting value: an operator that proposes a negative age would otherwise
            // produce a silently wrong covariate instead of a rejection.
            if (timeThreshold.getLower() == null || timeThreshold.getLower() < 0.0) {
                timeThreshold.setLower(0.0);
            }
            if (timeThreshold.getValue() < 0.0) {
                throw new IllegalArgumentException(getID() + ": timeThreshold starts at "
                        + timeThreshold.getValue() + "; it is an age and must be >= 0.");
            }
        }

        if (timeEffect) {
            if (referenceTimeInput.get() == null) {
                throw new IllegalArgumentException(getID() + ": timeEffect=\"true\" "
                        + "requires referenceTime. It is the age at which clock.rate is "
                        + "the branch rate; without it clock.rate would mean the rate at "
                        + "age 1, which no prior written for this analysis expects. Use a "
                        + "value in the middle of the branch midpoint ages.");
            }
            referenceTime = referenceTimeInput.get();
            if (!(referenceTime > 0.0)) {
                throw new IllegalArgumentException(getID()
                        + ": referenceTime must be > 0, got " + referenceTime + ".");
            }
            logReferenceTime = Math.log(referenceTime);
            Log.info.println(getID() + ": time-dependent rate effect ON, column "
                    + timeColumn + " of " + columns + ", referenceTime = "
                    + referenceTime + (timeFloor > 0 ? ", timeFloor = " + timeFloor : "")
                    + ". clock.rate is the rate of a branch with midpoint age "
                    + referenceTime + ".");
            if (timeThreshold != null) {
                Log.info.println(getID() + ": TDRmix threshold ON (starting value "
                        + timeThreshold.getValue() + ", "
                        + (timeThreshold.isEstimatedInput.get() ? "ESTIMATED" : "fixed")
                        + "). The covariate is the branch-length average of "
                        + "max(age, threshold), not the midpoint; no decay applies to "
                        + "branches younger than the threshold.");
            }
        } else if (referenceTimeInput.get() != null) {
            throw new IllegalArgumentException(getID() + ": referenceTime was given but "
                    + "timeEffect is false, so it would be ignored. Set timeEffect=\"true\" "
                    + "or remove referenceTime.");
        }

        designKnown = false;
    }

    /**
     * The time covariate for a branch: log(effective age / referenceTime).
     *
     * <p>Without a threshold the effective age is the branch MIDPOINT, which is BEAST X's
     * {@code ContinuousBranchValueProvider.MidPoint} and what Phase 1 was validated
     * against bit for bit.
     *
     * <p>With a threshold {@code b} it is instead the branch-length AVERAGE of
     * {@code max(age, b)} over the branch, which is BEAST X's
     * {@code ContinuousBranchValueProvider.ConstrainedMidPoint}. Writing {@code c} and
     * {@code p} for the child and parent node heights, that average is
     *
     * <pre>
     *   p &lt;= b          ->  b                                   (branch wholly recent)
     *   c &lt; b &lt; p       ->  (p^2/2 + b^2/2 - b*c) / (p - c)      (branch straddles b)
     *   c &gt;= b          ->  (c + p) / 2                          (branch wholly ancient)
     * </pre>
     *
     * the middle case being {@code [b(b-c) + (p^2-b^2)/2] / (p-c)}, i.e. the exact
     * integral, not an approximation. NOTE that this is NOT the same as flooring the
     * midpoint at {@code b}: for a branch straddling the threshold the two disagree, and
     * flooring also puts a kink in the covariate as a function of the node heights where
     * the exact average is smooth. The difference matters precisely for the branches the
     * threshold is there to describe.
     *
     * <p>timeFloor is applied last in both cases, as a pure log(0) guard.
     *
     * <p>Public so a logger or a test can check it against the tree directly.
     */
    public double getTimeCovariate(Node node) {
        if (node.isRoot()) {
            return 0.0;                 // the root has no branch
        }
        final double child  = node.getHeight();
        final double parent = node.getParent().getHeight();

        double age;
        if (timeThreshold == null) {
            age = 0.5 * (child + parent);
        } else {
            final double b = timeThreshold.getValue();
            if (parent <= b) {
                age = b;
            } else if (child >= b) {
                age = 0.5 * (child + parent);
            } else {
                // Straddles the threshold. parent > b > child, so parent > child and the
                // denominator cannot be zero here.
                age = (0.5 * parent * parent + 0.5 * b * b - b * child) / (parent - child);
            }
        }

        if (age < timeFloor) {
            age = timeFloor;
        }
        if (!(age > 0.0)) {
            throw new IllegalArgumentException(getID() + ": branch " + node.getNr()
                    + " has effective age " + age + ", and log of that is not finite. "
                    + "This happens when a branch of length zero sits at the present. Set "
                    + "timeFloor to a small positive age to guard it.");
        }
        return Math.log(age) - logReferenceTime;
    }

    /**
     * Rebuild the design matrix against the CURRENT tree. Necessary on every
     * topology change: monophyly fixes which taxa form a clade, not which branches
     * sit inside it, and node numbering is not stable across moves either.
     */
    private void buildDesign() {
        design = computeDesign();
        designKnown = true;
        if (!monophylyChecked) {
            monophylyChecked = true;
            warnIfNotMonophyletic();
        }
    }

    /**
     * Warn once, on the first design build, about any clade that is not monophyletic.
     *
     * This runs on the first build rather than in initAndValidate because at
     * initAndValidate the tree is still BEAST's default one; the starting tree supplied
     * by an init element has not been installed yet.
     *
     * It is a warning and not an exception on purpose. A proposal that transiently breaks
     * monophyly is evaluated BEFORE the prior rejects it, so throwing would kill
     * perfectly valid chains. A clade that is already broken at the start, though, is
     * almost always a misspecified taxon set or a bad starting tree.
     */
    private void warnIfNotMonophyletic() {
        for (CladeDesign c : clades) {
            if (isMonophyletic(c)) {
                continue;
            }
            int have = c.getTaxonSet().asStringList().size();
            Node mrca = TreeUtils.getCommonAncestorNode(
                    tree, new LinkedHashSet<>(c.getTaxonSet().asStringList()));
            Log.warning.println("WARNING: " + getID() + ": clade " + c.getID()
                    + " (column " + c.getCategory() + ") is NOT monophyletic on the "
                    + "starting tree. Its common ancestor subtends "
                    + (mrca == null ? 0 : mrca.getLeafNodeCount()) + " tips but the taxon "
                    + "set has " + have + ". The column will paint branches outside the "
                    + "clade, and columns may overlap, in which case a branch carries the "
                    + "SUM of their coefficients. Constrain it with an MRCAPrior "
                    + "monophyletic=\"true\".");
            if (c.includeStem()) {
                Log.warning.println("         includeStem=\"true\" makes this worse: the "
                        + "stem is then the branch above a larger, unintended group, and "
                        + "if the ancestor is the root the column can end up with no "
                        + "branches at all and its coefficient unidentified.");
            }
        }
    }

    /** Is this clade monophyletic on the current tree? */
    public boolean isMonophyletic(CladeDesign c) {
        Set<String> taxa = new LinkedHashSet<>(c.getTaxonSet().asStringList());
        Node mrca = TreeUtils.getCommonAncestorNode(tree, taxa);
        return mrca != null && mrca.getLeafNodeCount() == taxa.size();
    }

    /**
     * Computes the design against the current tree and returns it, without touching
     * the cache. Public so a validator can compare a freshly computed design against
     * the cached one; they must always agree.
     */
    public boolean[][] computeDesign() {
        final int nodeCount = tree.getNodeCount();
        // Clade columns only. The time column is continuous and is computed from the
        // node heights on demand, so it is deliberately not part of this matrix and
        // not cached: it changes on every height move, and caching it would turn a
        // few arithmetic operations into a per-state matrix copy in store().
        final int k = cladeColumns;
        final boolean[][] d = new boolean[nodeCount][k];

        for (CladeDesign c : clades) {
            Set<String> taxa = new LinkedHashSet<>(c.getTaxonSet().asStringList());
            Node mrca = TreeUtils.getCommonAncestorNode(tree, taxa);
            if (mrca == null) {
                throw new RuntimeException(getID() + ": no common ancestor found for "
                        + c.getTaxonSet().getID());
            }
            final int col = c.getCategory();
            final boolean excludeInternal = c.excludeClade();
            final boolean includeTerminal = c.includeTerminal();

            Set<Integer> taxonTipNrs = new HashSet<>();
            for (Node leaf : tree.getExternalNodes()) {
                if (taxa.contains(leaf.getID())) {
                    taxonTipNrs.add(leaf.getNr());
                }
            }
            markSteinerSubtree(mrca, col, d, excludeInternal, includeTerminal, taxonTipNrs);
            if (c.includeStem() && !mrca.isRoot()) {
                d[mrca.getNr()][col] = true;     // the branch subtending the MRCA
            }
        }
        return d;
    }

    /**
     * Marks branches on the Steiner subtree connecting the taxon tips through
     * node. Only branches on paths from node down to tips in taxonTipNrs are
     * candidates; the flags control which of those are actually marked.
     *
     * For a monophyletic group the Steiner subtree IS the full subtree, so
     * this is backward-compatible. For a non-monophyletic group it restricts
     * the painting to just the connecting branches.
     *
     * Returns true if any taxon tip exists in the subtree rooted at node.
     */
    private boolean markSteinerSubtree(Node node, int col, boolean[][] d,
                                        boolean excludeInternal, boolean includeTerminal,
                                        Set<Integer> taxonTipNrs) {
        if (node.isLeaf()) {
            boolean isTaxon = taxonTipNrs.contains(node.getNr());
            if (isTaxon && includeTerminal) {
                d[node.getNr()][col] = true;
            }
            return isTaxon;
        }

        boolean anyTaxonBelow = false;
        for (Node child : node.getChildren()) {
            boolean childHasTaxon = markSteinerSubtree(child, col, d,
                    excludeInternal, includeTerminal, taxonTipNrs);
            if (childHasTaxon && !child.isLeaf() && !excludeInternal) {
                d[child.getNr()][col] = true;
            }
            anyTaxonBelow |= childHasTaxon;
        }
        return anyTaxonBelow;
    }

    @Override
    public double getRateForBranch(Node node) {
        if (node.isRoot()) {
            return 1;   // the root has no branch; match the parent class
        }
        if (!designKnown) {
            synchronized (this) {
                if (!designKnown) {
                    buildDesign();
                }
            }
        }

        double linearPredictor = 0.0;
        final boolean[] row = design[node.getNr()];
        for (int k = 0; k < row.length; k++) {
            if (row[k]) {
                linearPredictor += coefficient.getValue(k);
            }
        }
        if (timeColumn >= 0) {
            linearPredictor += coefficient.getValue(timeColumn) * getTimeCovariate(node);
        }

        return super.getRateForBranch(node) * Math.exp(linearPredictor);
    }

    /**
     * The parent class has its tree-dirty check commented out, so it never
     * recomputes on a topology change. The design matrix does depend on the
     * topology, so that check has to be reinstated here.
     *
     * somethingIsDirty() is also true for a height-only move, which is what the time
     * effect needs: its covariate is a function of the node heights, so a branch rate
     * can change with no topology change at all. The clade design is then rebuilt
     * needlessly, which costs a getCommonAncestorNode per clade and is the price of
     * keeping one dirty flag.
     */
    @Override
    protected boolean requiresRecalculation() {
        boolean parentDirty = super.requiresRecalculation();

        if (tree.somethingIsDirty()) {
            designKnown = false;
            return true;
        }
        if (coefficient.somethingIsDirty()) {
            return true;
        }
        // The threshold enters every branch's covariate, so a move on it changes every
        // rate even with the tree untouched. The time column is deliberately not cached,
        // so saying "dirty" is all that is needed.
        if (timeThreshold != null && timeThreshold.somethingIsDirty()) {
            return true;
        }
        return parentDirty;
    }

    @Override
    public void store() {
        if (design != null) {
            storedDesign = new boolean[design.length][];
            for (int i = 0; i < design.length; i++) {
                storedDesign[i] = design[i].clone();
            }
        }
        super.store();
    }

    @Override
    public void restore() {
        if (storedDesign != null) {
            design = storedDesign;
            storedDesign = null;
            designKnown = true;
        } else {
            designKnown = false;
        }
        super.restore();
    }

    /** Exposed so a logger or a test can dump the realised design. */
    public boolean[][] getDesign() {
        if (!designKnown) {
            buildDesign();
        }
        return design;
    }

    /** Number of design columns, i.e. the dimension of the coefficient vector. */
    public int getNumberOfColumns() {
        return coefficient.getDimension();
    }

    /** Number of CLADE design columns, i.e. the width of the cached boolean design. */
    public int getNumberOfCladeColumns() {
        return cladeColumns;
    }

    /** Is the time-dependent rate effect switched on? */
    public boolean hasTimeEffect() {
        return timeColumn >= 0;
    }

    /** Index of the time column in the coefficient vector, or -1 when absent. */
    public int getTimeColumn() {
        return timeColumn;
    }

    /** The age at which clock.rate is the branch rate; NaN when no time effect. */
    public double getReferenceTime() {
        return referenceTime;
    }

    /** True when the TDRmix threshold is in use. */
    public boolean hasTimeThreshold() {
        return timeThreshold != null;
    }

    /** The current TDRmix threshold age, or NaN when there is none. */
    public double getTimeThreshold() {
        return timeThreshold == null ? Double.NaN : timeThreshold.getValue();
    }

    /** The clade design elements, in the order they were given. */
    public List<CladeDesign> getClades() {
        return clades;
    }

    /** The tree this clock is attached to. */
    public Tree getTree() {
        return tree;
    }
}
