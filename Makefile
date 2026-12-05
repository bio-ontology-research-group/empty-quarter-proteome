# One entry point for the current manuscript (manuscript/sorting_draft.tex).
# make            habitat tests from the six input tables, summaries, figures, checks and the PDF
# make checks | figures | paper | tests | summaries | cluster   single steps (see manuscript/sorting_draft/Makefile)
SD = manuscript/sorting_draft
.PHONY: all analyses tests summaries figures checks paper cluster quick-tests verify-tests supporting-analyses publication-tables clean
all analyses tests summaries figures checks paper cluster quick-tests verify-tests supporting-analyses publication-tables clean:
	$(MAKE) -C $(SD) $@ INPUT=inputs REPRO_ROOT=../../reproducibility
