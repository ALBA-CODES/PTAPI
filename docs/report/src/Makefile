# PTAPI v2 - technical report / relatorio tecnico
#   make         builds both PDFs: ../PTAPI-v2.pdf (Portuguese) and ../PTAPI-v2-en.pdf (English)
#   make pt      only the Portuguese one      make en   only the English one
#   make clean   removes the intermediate files
#
# LuaLaTeX, three passes because of the table of contents. Needs TeX Live with
# the packages babel-portuges, babel-english, listings, booktabs, pgf, tcolorbox,
# titlesec, enumitem, microtype, unicode-math, libertinus-fonts and dejavu. A TeX
# Live installed in the home folder (~/texlive) is found without changing PATH.
TEXBIN := $(firstword $(wildcard $(HOME)/texlive/bin/*))
ifneq ($(TEXBIN),)
export PATH := $(TEXBIN):$(PATH)
endif
B   = build
TEX = lualatex -interaction=nonstopmode -halt-on-error -output-directory=$(B)

# $(call build,source-name): three passes of source-name.tex into build/
define build
	mkdir -p $(B)
	$(TEX) $(1).tex > $(B)/$(1)-pass1.txt || { tail -30 $(B)/$(1)-pass1.txt; exit 1; }
	$(TEX) $(1).tex > $(B)/$(1)-pass2.txt || { tail -30 $(B)/$(1)-pass2.txt; exit 1; }
	$(TEX) $(1).tex > $(B)/$(1)-pass3.txt || { tail -30 $(B)/$(1)-pass3.txt; exit 1; }
endef

all: pt en
pt: ../PTAPI-v2.pdf
en: ../PTAPI-v2-en.pdf

../PTAPI-v2.pdf: documento.tex guia.cpp
	$(call build,documento)
	cp $(B)/documento.pdf $@

../PTAPI-v2-en.pdf: document-en.tex guide.cpp
	$(call build,document-en)
	cp $(B)/document-en.pdf $@

clean:
	rm -rf $(B)

.PHONY: all pt en clean
