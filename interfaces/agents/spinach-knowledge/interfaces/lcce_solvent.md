# Importing the local CCE solvent box

`interfaces/lcce_solvent.m` treats the first CC1 row as an atom count. The
electron sits at the unweighted **all-atom** centroid; selecting H atoms
before taking the centroid changes the model. The radius cutoff is
inclusive and the remaining H sites retain their original file order.
The AMBER and OPLS example boxes are unmodified copies of the CC1 files
in the [Soetbeer and Jeschke deposit](https://doi.org/10.5281/zenodo.24462323)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).

The CHARMM36 box (`glycerol_charmm_box.cc1`) was adapted from
`TEMPO_Gly_70A.pdb` in the [coordinate supplement by Jahn, Canarie, and Stoll](https://doi.org/10.1021/acs.jpclett.2c00939.s002)
by removing the TEMPO radical and massless TIP4P water sites. This box alone
is licensed for non-commercial use under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

The hyperfine tensors reconstruct the azimuthal convention used by
`mk_cluster` in doi:10.5281/zenodo.24462323. Away from the equator the
tensor axis is equivalent, up to reversal, to (x,y,−|z|), not necessarily
to the electron–proton direction. This applies **only** to the hyperfine
tensor: the Spinach coordinates still describe the actual nuclei and
control the proton–proton dipoles, cluster neighbours, and radial bins.
Dipolar network creation is switched off; the local calculation supplies
the secular proton dipoles on the required bonds. A caller using a different
hyperfine convention can supply its own Spinach input tensors directly.
