package mixedeffectsclock;

import beast.base.core.BEASTObject;
import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.alignment.TaxonSet;

@Description("One column entry of the mixed-effects clock design matrix: a clade, "
        + "optionally including its stem branch, optionally the stem only, optionally "
        + "only the terminal branches. Several CladeDesign elements sharing a category "
        + "load on the same coefficient.")
public class CladeDesign extends BEASTObject {

    final public Input<TaxonSet> taxonsetInput = new Input<>("taxonset",
            "taxa whose most recent common ancestor defines the clade",
            Input.Validate.REQUIRED);

    final public Input<Boolean> includeStemInput = new Input<>("includeStem",
            "also assign the branch subtending the clade's MRCA (default false)", false);

    final public Input<Boolean> includeTerminalInput = new Input<>("includeTerminal",
            "assign the terminal (tip) branches inside the clade. Left unset it defaults "
          + "to the OPPOSITE of excludeClade: a plain clade paints its tips, and "
          + "excludeClade=\"true\" paints the stem alone, which is what it meant before "
          + "the flag existed. Set it explicitly to get the third combination, "
          + "excludeClade=\"true\" with includeTerminal=\"true\", which paints the tips "
          + "of a group without the internal branches connecting them.");

    final public Input<Boolean> excludeCladeInput = new Input<>("excludeClade",
            "exclude the internal (non-terminal) branches inside the clade (default false)",
            false);

    final public Input<Integer> categoryInput = new Input<>("category",
            "index of the coefficient this clade loads on, counting from 0", 0);

    /** includeTerminal after the !excludeClade default has been applied. */
    private boolean includeTerminal;

    @Override
    public void initAndValidate() {
        if (categoryInput.get() < 0) {
            throw new IllegalArgumentException(getID() + ": category must be >= 0");
        }
        // The default is !excludeClade rather than a constant, so that excludeClade
        // keeps the meaning it had before includeTerminal existed: the stem alone.
        // A constant true silently repainted the tip branches of every
        // excludeClade="true" clade when the flag was introduced.
        includeTerminal = includeTerminalInput.get() != null
                ? includeTerminalInput.get()
                : !excludeCladeInput.get();

        if (excludeCladeInput.get() && !includeStemInput.get() && !includeTerminal) {
            throw new IllegalArgumentException(getID()
                    + ": excludeClade=\"true\" with includeStem=\"false\" and "
                    + "includeTerminal=\"false\" assigns no branches at all");
        }
    }

    public int getCategory()        { return categoryInput.get(); }
    public boolean includeStem()    { return includeStemInput.get(); }
    public boolean includeTerminal(){ return includeTerminal; }
    public boolean excludeClade()   { return excludeCladeInput.get(); }
    public TaxonSet getTaxonSet()   { return taxonsetInput.get(); }
}
