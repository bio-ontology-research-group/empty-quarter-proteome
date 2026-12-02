# One entry point for the current manuscript (manuscript/sorting_draft.tex).
# make            habitat tests from the six input tables, summaries, figures, checks and the PDF
# make checks | figures | paper | tests | summaries | cluster   single steps (see manuscript/sorting_draft/Makefile)
SD = manuscript/sorting_draft
.PHONY: all tests summaries figures checks paper cluster
all tests summaries figures checks paper cluster:
	$(MAKE) -C $(SD) $@ INPUT=inputs REPRO_ROOT=../../reproducibility
