.. _faq:


FAQ
===

Does OrthoHMM work on nucleotide sequences?
-------------------------------------------

Currently, OrthoHMM only works on protein sequences. 


What input does OrthoHMM need?
------------------------------

OrthoHMM needs one protein FASTA file per species, placed together in an input
directory. See :doc:`the installation and usage guide </index>` for an example.

Do I need to install HMMER or MCL?
----------------------------------

No. The standard pipeline uses a built-in profile-HMM search engine and Leiden
clustering. HMMER and MCL are needed only for the optional legacy search and
clustering modes.

Do I need a species tree?
-------------------------

No. The default analysis uses sequences alone. If you turn on phylogenetic
reconciliation, OrthoHMM infers a species tree from single-copy families unless
you supply a rooted Newick tree.

Is there a website application of OrthoHMM?
-------------------------------------------

Not at this time.


I am having trouble installing OrthoHMM, what should I do?
----------------------------------------------------------

Please install OrthoHMM using a virtual environment as directed in the installation instructions.
If you are still running into issues after installing in a virtual environment, please contact the
main software developer via email_, Bluesky_, or Twitter_.

.. _email: https://jlsteenwyk.com/contact.html
.. _bluesky: https://bsky.app/profile/jlsteenwyk.bsky.social
.. _twitter: https://twitter.com/jlsteenwyk

|
