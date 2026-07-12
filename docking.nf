process GENERATE_MOLECULES {
    publishDir "results", mode: 'copy'

    input:
    val seed_smiles

    output:
    path "generated_molecules.csv"

    script:
    """
    python3 ${projectDir}/bin/generate_molecules.py "$seed_smiles" 15 20 > generated_molecules.csv
    """
}
process CONVERT_GENERATED {
    input:
    tuple val(id), val(smiles)

    output:
    path "${id}.pdbqt"

    script:
    """
    echo "$smiles" > ${id}.smi
    obabel ${id}.smi -O ${id}.pdbqt --gen3d
    """
}

process ADMET_FILTER {
    publishDir "results", mode: 'copy'

    input:
    path smiles_file

    output:
    path "admet_results.csv"

    script:
    """
    python3 ${projectDir}/bin/admet_filter.py $smiles_file > admet_results.csv
    """
}

process DOCK {
    publishDir "results", mode: 'copy'
    errorStrategy 'ignore'

    input:
    path receptor
    path ligand

    output:
    path "*_docked.pdbqt"
    path "*_docked.log"

    script:
    def name = ligand.baseName
    """
    vina --receptor $receptor \
         --ligand $ligand \
         --center_x ${params.center_x} --center_y ${params.center_y} --center_z ${params.center_z} \
         --size_x 20 --size_y 20 --size_z 20 \
         --exhaustiveness 8 \
         --seed 42 \
         --out ${name}_docked.pdbqt \
         > ${name}_docked.log
    """
}
process PARSE_RESULTS {
    publishDir "results", mode: 'copy'

    input:
    path logs

    output:
    path "ranked_results.csv"

    script:
    """
    for f in $logs; do
        name=\$(basename \$f _docked.log)
        score=\$(awk '/^-----/{getline; print \$2; exit}' \$f)
        echo "\$name,\$score" >> unsorted.csv
    done
    echo "compound,best_affinity_kcal_mol" > ranked_results.csv
    sort -t',' -k2 -n unsorted.csv >> ranked_results.csv
    """
}
process MERGE_RESULTS {
    publishDir "results", mode: 'copy'

    input:
    path docking_csv
    path admet_csv
    path ml_csv

    output:
    path "master_results.csv"

    script:
    """
    python3 ${projectDir}/bin/merge_results.py $docking_csv $admet_csv $ml_csv
    """
}
process ML_RESCORE {
    publishDir "results", mode: 'copy'

    input:
    path admet_csv

    output:
    path "ml_rescored.csv"

    script:
    """
    echo "name,smiles,predicted_pIC50" > ml_rescored.csv
    tail -n +2 $admet_csv | while IFS=',' read -r name smiles verdict mw logp hbd hba; do
        python3 ${projectDir}/bin/rescore.py ${projectDir}/bin/rescoring_model.pkl "\$name" "\$smiles" >> ml_rescored.csv
    done
    """
}

workflow {
    receptor_ch = Channel.value(file(params.receptor))
    ligands_ch  = Channel.fromPath(params.compounds)
    smiles_ch   = Channel.value(file("data/compounds/compounds.smi"))
    seed_ch     = Channel.value("CCCOc1cc(cc(c1)Cl)C2=CC(=CN(C2=O)c3cccnc3)c4ccccc4C#N")

    gen_out = GENERATE_MOLECULES(seed_ch)

    gen_ligands_ch = gen_out
        .splitCsv(header: true)
        .map { row -> tuple(row.candidate_id, row.smiles) }

    gen_pdbqt_ch = CONVERT_GENERATED(gen_ligands_ch)

    all_ligands_ch = ligands_ch.mix(gen_pdbqt_ch)

    admet_out = ADMET_FILTER(smiles_ch)

    dock_out = DOCK(receptor_ch, all_ligands_ch)

    parse_out = PARSE_RESULTS(dock_out[1].collect())
    ml_out = ML_RESCORE(admet_out)

    MERGE_RESULTS(parse_out, admet_out, ml_out)
}
