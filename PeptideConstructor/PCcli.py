"""This module is part of the PeptideConstructor library, written by CharlesHahn. This pacage is based on Lun4m/PeptideBuilder.git and clauswilke/PeptideBuilder.git. 

This PCcli module allows you to create (DL-) peptide with different secondary structures in a simple way. And obviously, it's a CLI program.

This file is provided to you under the MIT License."""

import time
import argparse
import Bio.PDB

from .api import seq2pep


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-s",
        required=True,
        help="the sequence of peptide. Uppercase for L amino acid, lowercase for D amino acid. eg. KlvAfFk",
    )
    parser.add_argument("-o", required=True, help="output pdb file")
    parser.add_argument(
        "-cap",
        default=0,
        type=int,
        choices=[0, 1, 2, 3],
        help="whether to add capping. 0: default, no capping, 1 : capping, 2: only add ACE at N terminal, 3 : only add NME at C terminal.",
    )
    parser.add_argument(
        "-ss",
        default="l",
        choices=["a", "b", "l", "la", "lb"],
        help="second structure. l : line, default; a : alpha helix; b : beta sheet; la : left hand helix; lb : mirror inverted beta sheet. ",
    )
    args = parser.parse_args()

    ## convert sequence to peptide
    try:
        pep, seq = seq2pep(args.s, args.cap, args.ss)
    except ValueError as e:
        parser.error(str(e))

    ## write peptide structure to pdb file
    try:
        out = Bio.PDB.PDBIO()
        out.set_structure(pep)
        out.save(args.o)

        ## add sequence information into pdb file
        with open(args.o, "r") as fo:
            pdb_content = fo.read()
        with open(args.o, "w") as fo:
            fo.write(
                "USER  Sequence : {} \n".format(
                    "-".join([str(i + 1) + seq[i] for i in range(len(seq))])
                )
            )
            fo.write(
                "USER  generated at {} \n".format(time.strftime("%Y-%m-%d %H:%M:%S"))
            )
            fo.write(pdb_content)
    except OSError as e:
        parser.error(str(e))

    ## print ending message
    print(
        " ==> Peptide {} has been generated and saved to {}. \n ==> May you good day !".format(
            "-".join([str(i + 1) + seq[i] for i in range(len(seq))]), args.o
        )
    )


if __name__ == "__main__":
    main()
