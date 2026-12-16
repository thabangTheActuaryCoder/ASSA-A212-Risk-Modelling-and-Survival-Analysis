# Build all ASSA A212 Risk Modelling & Survival Analysis Beamer slide decks
PDFLATEX := pdflatex -interaction=nonstopmode -halt-on-error
SLIDE_DIR := slides
PDF_DIR := pdf
NOTES_PDF_DIR := notes/slides-pdf
TEX_FILES := $(wildcard $(SLIDE_DIR)/L*.tex)
PDF_FILES := $(patsubst $(SLIDE_DIR)/%.tex,$(PDF_DIR)/%.pdf,$(TEX_FILES))

.PHONY: all clean sync-notes

all: $(PDF_FILES) sync-notes

$(PDF_DIR)/%.pdf: $(SLIDE_DIR)/%.tex style/khalanga-assa-beamer.sty
	@mkdir -p $(PDF_DIR) $(NOTES_PDF_DIR)
	cd $(SLIDE_DIR) && TEXINPUTS="../style//:" $(PDFLATEX) $(notdir $<) >/dev/null
	cd $(SLIDE_DIR) && TEXINPUTS="../style//:" $(PDFLATEX) $(notdir $<) >/dev/null
	mv $(SLIDE_DIR)/$*.pdf $@
	cp $@ $(NOTES_PDF_DIR)/$*.pdf
	rm -f $(SLIDE_DIR)/$*.aux $(SLIDE_DIR)/$*.log $(SLIDE_DIR)/$*.nav $(SLIDE_DIR)/$*.out $(SLIDE_DIR)/$*.snm $(SLIDE_DIR)/$*.toc $(SLIDE_DIR)/$*.vrb

sync-notes:
	@mkdir -p $(NOTES_PDF_DIR)
	@cp -f $(PDF_DIR)/*.pdf $(NOTES_PDF_DIR)/ 2>/dev/null || true

clean:
	rm -f $(SLIDE_DIR)/*.aux $(SLIDE_DIR)/*.log $(SLIDE_DIR)/*.nav $(SLIDE_DIR)/*.out $(SLIDE_DIR)/*.snm $(SLIDE_DIR)/*.toc $(SLIDE_DIR)/*.vrb $(PDF_DIR)/*.pdf $(NOTES_PDF_DIR)/*.pdf
