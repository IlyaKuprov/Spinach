# Ethyl TROSY with two mobile torsions

The terminal carbon and its three protons form a four-spin system in each of nine conformations. The deuterated linker sets the geometry but is not part of the active spin system. The two torsions can jump separately; their barriers need not be independent.

The embedded scan2kin2d rates and well energies refer to the same ordering of the relaxed PM6 surface. The first torsion varies fastest. The four atoms keep their identities across each reaction. Each reference shielding tensor follows its local methyl position, so its assignment to a particular proton cycles as the methyl group rotates. A proper least-squares rotation carries the reference tensors into the common scaffold frame.

The 14.1 T carbon and proton spectra illustrate differential relaxation at a 50 ns rotational correlation time. They are not a pulse-sequence simulation. Compare line shapes rather than absolute intensities with trosy_methyl: the nine populations here sum to one, whereas the three reference populations sum to three. Electronic barriers and transferred shieldings are approximations. Resolve the narrow components with finer frequency sampling before fitting linewidths.
