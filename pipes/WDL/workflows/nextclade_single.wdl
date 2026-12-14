version 1.1

import "../tasks/tasks_nextstrain.wdl" as nextstrain

workflow nextclade_single {
    meta {
        description: "Run Nextclade on a single genome, using the Nextclade dataset(s) that a nextclade-by-taxid table lists for its taxid. A segmented virus may have several datasets (e.g. influenza HA and NA): then nextclade_dataset is a '|'-delimited list of them, and every other String output holds one '|'-separated element per dataset, in the same order (an element is empty if that dataset produced no value). nextclade_tsv is one table with a nextclade_dataset column; the JSON outputs are arrays in dataset order. Nothing runs if the taxid has no dataset."
        allowNestedInputs: true
    }

    parameter_meta {
        nextclade_dataset: {
            description: "The Nextclade dataset(s) run, '|'-delimited. Element i names the dataset behind element i of every other output."
        }
    }

    call nextstrain.taxid_to_nextclade_dataset_name

    if (defined(taxid_to_nextclade_dataset_name.nextclade_dataset_name) 
        && taxid_to_nextclade_dataset_name.nextclade_dataset_name != "") {

        String dataset = taxid_to_nextclade_dataset_name.nextclade_dataset_name

        call nextstrain.nextclade_one_sample {
            input:
                dataset_name = dataset
        }
    }

    output {
        String? nextclade_dataset  = dataset
        String? nextclade_clade    = nextclade_one_sample.nextclade_clade
        File?   nextclade_tsv      = nextclade_one_sample.nextclade_tsv
        Array[File]? nextclade_json = nextclade_one_sample.nextclade_json
        Array[File]? nextclade_auspice_json = nextclade_one_sample.auspice_json
        String? nextclade_aa_subs  = nextclade_one_sample.aa_subs_csv
        String? nextclade_aa_dels  = nextclade_one_sample.aa_dels_csv
        String? nextclade_shortclade = nextclade_one_sample.nextclade_shortclade
        String? nextclade_subclade = nextclade_one_sample.nextclade_subclade
        String? nextclade_pango    = nextclade_one_sample.nextclade_pango
        String? nextclade_version  = nextclade_one_sample.nextclade_version
    }
}
