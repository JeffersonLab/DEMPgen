

61;8401;1c# Stephen JD Kay (stephen.kay@york.ac.uk) - 16/12/2026 - University of York

The steps below were carried out within eic-shell on the JLab iFarm using:

- jug_dev: master-nightly-9af77e1fb561a1f37f3e488ba71bbaaaeb6e9128
- eic_container: 9af77e1fb561a1f37f3e488ba71bbaaaeb6e9128
- 52e3lse afterburner@0.2.1~ipo+root+zlib build_system=cmake build_type=Release generator=make

To reproduce the files used for the December 2026 simulation campaign from DEMPgen, follow the steps below:

- Download the version 1.2.5 release, develop branch, Commit 3992c06, of the generator from https://github.com/JeffersonLab/DEMPgen.

- After successfully compliling the genertor by following the instructions in the README.md file, remember to source setup.csh before running DEMPgen. Then, execute DEMPgen on the .json config files included in this directory. These were executed via -
  - ./build/DEMPgen Config_EIC_5on41_ip6_pi+_q2_3_10_45700000.json
  - ./build/DEMPgen Config_EIC_5on41_ip6_pi+_q2_10_20_115000000.json
  - ./build/DEMPgen Config_EIC_5on41_ip6_pi+_q2_20_35_136000000.json
  - ./build/DEMPgen Config_EIC_5on100_ip6_pi+_q2_3_10_100800000.json
  - ./build/DEMPgen Config_EIC_5on100_ip6_pi+_q2_10_20_211000000.json
  - ./build/DEMPgen Config_EIC_5on100_ip6_pi+_q2_20_35_300000000.json
  - ./build/DEMPgen Config_EIC_10on100_ip6_pi+_q2_3_10_68400000.json
  - ./build/DEMPgen Config_EIC_10on100_ip6_pi+_q2_10_20_149000000.json
  - ./build/DEMPgen Config_EIC_10on100_ip6_pi+_q2_20_35_281000000.json
  - ./build/DEMPgen Config_EIC_18on275_ip6_pi+_q2_3_10_97000000.json
  - ./build/DEMPgen Config_EIC_18on275_ip6_pi+_q2_10_20_186000000.json
  - ./build/DEMPgen Config_EIC_18on275_ip6_pi+_q2_20_35_450000000.json

 - The .txt files generated from the execution of the commands above are recorded in a sub directory within this folder -
    - pion - pi+ commands, subdivided into each beam energy combo

- The commands above also produce the output in an optional root output format. These files are produced and backed up on multiple systems, but are not included on GitHub.
  - Contact Stephen Kay (stephen.kay@york.ac.uk) for access to these root files

- Once the files are generated with DEMPgen, they are processed through the Monte Carlo Afterburner (https://github.com/eic/afterburner) to incorporate crossing angle, beam  effects, and veterx spread for the EIC.
  - For some reason, they had an extraneous "eic_" in the file name in this iteration

- This is done by running the following command (still within eic-shell):
  - 'abconv' runs the afterburner
    - The first argument is the input file path.
    - The last argument is the output file name, based on the given input file.
    - The pion files were processed from the /work/eic/users/sjdkay/Dec2026_Campaign_Input directory (within eic-shell) -
      - abconv Generator_Output/pion/5on41/eic_eic_DEMPgen_5on41_ip6_pi+_q2_3_10_45700000.hepmc3 -o Afterburner_Output/pion/5on41/DEMPgen_v1.2.5_DEMP_Pi+_5x41_q2_3to10
      - abconv Generator_Output/pion/5on41/eic_eic_DEMPgen_5on41_ip6_pi+_q2_10_20_115000000.hepmc3 -o Afterburner_Output/pion/5on41/DEMPgen_v1.2.5_DEMP_Pi+_5x41_q2_10to20
      - abconv Generator_Output/pion/5on41/eic_eic_DEMPgen_5on41_ip6_pi+_q2_20_35_136000000.hepmc3 -o Afterburner_Output/pion/5on41/DEMPgen_v1.2.5_DEMP_Pi+_5x41_q2_20to35
      - abconv Generator_Output/pion/5on100/eic_eic_DEMPgen_5on100_ip6_pi+_q2_3_10_100800000.hepmc3 -o Afterburner_Output/pion/5on100/DEMPgen_v1.2.5_DEMP_Pi+_5x100_q2_3to10
      - abconv Generator_Output/pion/5on100/eic_eic_DEMPgen_5on100_ip6_pi+_q2_10_20_211000000.hepmc3 -o Afterburner_Output/pion/5on100/DEMPgen_v1.2.5_DEMP_Pi+_5x100_q2_10to20
      - abconv Generator_Output/pion/5on100/eic_eic_DEMPgen_5on100_ip6_pi+_q2_20_35_300000000.hepmc3 -o Afterburner_Output/pion/5on100/DEMPgen_v1.2.5_DEMP_Pi+_5x100_q2_20to35
      - abconv Generator_Output/pion/10on100/eic_eic_DEMPgen_10on100_ip6_pi+_q2_3_10_68400000.hepmc3 -o Afterburner_Output/pion/10on100/DEMPgen_v1.2.5_DEMP_Pi+_10x100_q2_3to10
      - abconv Generator_Output/pion/10on100/eic_eic_DEMPgen_10on100_ip6_pi+_q2_10_20_149000000.hepmc3 -o Afterburner_Output/pion/10on100/DEMPgen_v1.2.5_DEMP_Pi+_10x100_q2_10to20
      - abconv Generator_Output/pion/10on100/eic_eic_DEMPgen_10on100_ip6_pi+_q2_20_35_281000000.hepmc3 -o Afterburner_Output/pion/10on100/DEMPgen_v1.2.5_DEMP_Pi+_10x100_q2_20to35
      - abconv Generator_Output/pion/18on275/eic_eic_DEMPgen_18on275_ip6_pi+_q2_3_10_97000000.hepmc3 -o Afterburner_Output/pion/18on275/DEMPgen_v1.2.5_DEMP_Pi+_18x100_q2_3to10
      - abconv Generator_Output/pion/18on275/eic_eic_DEMPgen_18on275_ip6_pi+_q2_10_20_186000000.hepmc3 -o Afterburner_Output/pion/18on275/DEMPgen_v1.2.5_DEMP_Pi+_18x100_q2_10to20
      - abconv Generator_Output/pion/18on275/eic_eic_DEMPgen_18on275_ip6_pi+_q2_20_35_450000000.hepmc3 -o Afterburner_Output/pion/18on275/DEMPgen_v1.2.5_DEMP_Pi+_18x100_q2_20to35