# Resources

## high-LD-regions-hg38-GRCh38.txt

Regions of long-range linkage disequilibrium (for example the MHC on chr6 and
the chr8p23 inversion) on GRCh38, in PLINK `--exclude range` format:
chromosome, start, end, label (1-based). Variants in these regions are removed
before PCA, because they can produce principal components that reflect local
LD structure instead of genome-wide ancestry.

Copied unchanged from the PGS Catalog Calculator (pgsc_calc,
Apache-2.0), file `assets/ancestry/high-LD-regions-hg38-GRCh38.txt`:
<https://github.com/PGScatalog/pgsc_calc/tree/main/assets/ancestry>.
pgsc_calc in turn takes it from the plinkQC R package
(<https://github.com/cran/plinkQC/tree/master/inst/extdata>), which lifts the
list in Anderson et al. (2010) *Nature Protocols* 5:1564 and the University of
Michigan list
(<https://genome.sph.umich.edu/wiki/Regions_of_high_linkage_disequilibrium_(LD)>)
over to GRCh38.

## world_land.json

World coastline outline used by the combined report's map. Derived from
Natural Earth's `ne_110m_land` vector file, which Natural Earth places in the
public domain (https://www.naturalearthdata.com/about/terms-of-use/). The
polygons are reduced to longitude/latitude rings rounded to 0.01 degrees;
nothing else is changed. Natural Earth asks for no attribution, but it is
given here because the data is worth knowing about.
