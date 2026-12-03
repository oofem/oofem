# Minimal makefile for Sphinx documentation
#

# You can set these variables from the command line, and also
# from the environment for the first two.
SPHINXOPTS    ?=
SPHINXBUILD   ?= sphinx-build
SOURCEDIR     = .
BUILDDIR      = _build
RCP = scp

# Put it first so that "make" without argument is like "make help".
help:
	@$(SPHINXBUILD) -M help "$(SOURCEDIR)" "$(BUILDDIR)" $(SPHINXOPTS) $(O)

.PHONY: help Makefile

www-install:
ifdef INSTALLDIR
	cd _build; $(RCP) -r html $(INSTALLDIR)/resources/doc/matlibmanual
	cd _build; $(RCP) -r latex/oofemmateriallibrarymanual.pdf $(INSTALLDIR)/resources/doc/matlibmanual/matlibmanual.pdf
else
	echo "INSTALLDIR not defined"
endif

# Catch-all target: route all unknown targets to Sphinx using the new
# "make mode" option.  $(O) is meant as a shortcut for $(SPHINXOPTS).
%: Makefile
	@$(SPHINXBUILD) -M $@ "$(SOURCEDIR)" "$(BUILDDIR)" $(SPHINXOPTS) $(O)

#Create pdf from html. Need python module sphinx-simplepdf, i.e. pip install sphinx-simplepdf,
#and 'sphinx_simplepdf' added back to extensions in conf.py.
#Quite UGLY
#.PHONY: simplepdf
#simplepdf:
#	@$(SPHINXBUILD) -M simplepdf "$(SOURCEDIR)" "$(BUILDDIR)" $(SPHINXOPTS) $(O)
