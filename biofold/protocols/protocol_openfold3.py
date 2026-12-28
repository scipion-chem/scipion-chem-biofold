# **************************************************************************
# *
# * Authors:   Joaquin Algorta (joaquin.algorta@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import glob
import json
import os
import re
import string

import pyworkflow.protocol.params as params
from pwem.protocols import EMProtocol
from pyworkflow.object import String

from pwchem import Plugin
from biofold.constants import OPENFOLD3_DIC

from pwem.objects import AtomStruct, SetOfAtomStructs
from pwchem.utils.utilsFasta import parseFasta
from .protocol_chai import ProtChai


class ProtOpenFold3(EMProtocol):
    """
    Protocol to use OpenFold3 model.

    AI Generated:

        ProtOpenFold3 - User Manual

        Overview
        --------
        The ProtOpenFold3 protocol performs biomolecular structure prediction using
        the OpenFold3 modelling framework. It supports proteins, DNA, and RNA inputs
        and generates 3D structural models in CIF format.

        The model is run with the OpenBind checkpoint (of3-ob-...pt), the weights its
        setup downloads by default. All of the selected sequences are folded together
        as a single complex, one chain each.

        This protocol integrates sequence preprocessing, query preparation, OpenFold3
        execution, confidence score extraction, and structured output generation
        within the Scipion framework.

        Inputs
        ------
        Input origin can be selected from:

        1. **Sequence**:
           - A Sequence object defined within Scipion.
           - Supports protein, DNA, or RNA sequences.

        2. **SetOfSequences**:
           - Selects one sequence from a set.

        3. **AtomStruct**:
           - Extracts sequence from a provided structure.
           - Allows specifying chain ID and subsequence positions.

        4. **FASTA file**:
           - Direct input of a FASTA file containing one or more sequences.
           - Entity type (protein/DNA/RNA) is automatically inferred from the
             sequence.
           - Chain identifiers are read from the header when it names them, and
             assigned alphabetically otherwise.

        Additional input options:
        - **entityType**: Define biological type (Protein, DNA, RNA).
        - **inpChain**: Specify chain when using AtomStruct input.
        - **inpPositions**: Select specific residue ranges.
        - **inputList**: Merge multiple inputs into a single modelling job.

        Prediction Parameters
        ---------------------
        - **diffusionSamples**: Number of structures generated per seed.
        - **msa**: Compute alignments with the ColabFold MMseqs2 server.
        - **useTemplates**: Let OpenFold3 search for structural templates.
        - **seeds**: Comma-separated random seeds. Each one predicts the complex
          again, multiplying the number of output models.
        - **ckptFile**: Alternative model weights. Left empty, the only .pt file in
          OPENFOLD3_HOME is used.

        Workflow
        --------
        1. **Input Processing**:
           - Parses sequences from Sequence objects, AtomStruct objects,
             or FASTA files.
           - Infers entity type when required.
           - Writes every chain into a single OpenFold3 query JSON.

        2. **Model Execution**:
           - Executes `run_openfold predict` inside the configured Conda environment.
           - Writes a runner YAML with the seeds and the accelerator to use.
           - Optionally connects to the MSA server and searches for templates.
           - Stores generated CIF files under the protocol working directory, one
             directory per seed.

        3. **Score Extraction**:
           - Reads the ranking score of each model from the aggregated confidence
             file written beside it.
           - Automatically selects the highest-scoring structure.

        4. **Output Creation**:
           - Wraps all predicted CIF models into a SetOfAtomStructs object, each
             carrying its score.
           - Identifies and returns the best predicted structure separately.

        Outputs
        -------
        - **outputBestAtomStruct**: Best predicted 3D structure in CIF format
          (highest ranking score).
        - **outputSetOfAtomStructs**: Set containing all predicted structures.
        - **openfold3_scores.txt**: Summary file with the score of every model.

        Practical Recommendations
        -------------------------
        - Enable MSA usage for improved structural accuracy.
        - Use several seeds for more robust predictions in difficult cases, keeping
          in mind that each one costs a full prediction.
        - Templates are off by default, so a run depends only on the sequences and
          the MSA, which makes it reproducible.
        - To dock a library of ligands against a receptor, use the openfold3
          cofolding docking protocol instead: this one models a complex of sequences.

        Interpretation
        --------------
        The resulting AtomStruct corresponds to the top-ranked OpenFold3 prediction
        according to the ranking score of its aggregated confidence file.

        The output structures can be used for:

        - Structural visualization
        - Docking studies
        - Interaction analysis
        - Molecular dynamics simulations
        - Comparative structural modelling

        Warnings
        --------
        - Large sequences increase computational time and memory usage.
        - MSA server availability may affect runtime.
        - Without an MSA, OpenFold3 folds from the single sequence, which is
          markedly less accurate.
        - Ensure sequences are biologically valid and correctly formatted.

        Final Perspective
        -----------------
        ProtOpenFold3 provides an integrated interface for OpenFold3-based
        biomolecular structure prediction within Scipion. It streamlines sequence
        preparation, model execution, score evaluation, and structured result
        retrieval, enabling reproducible and automated structural modelling
        workflows.

        Reference: AlQuraishi Laboratory, OpenFold3
        (https://github.com/aqlaboratory/openfold3)
    """
    _label = 'openfold3 modelling'

    #: the query OpenFold3 writes its predictions under
    QUERY_NAME = 'openfold3_job'

    # -------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        """ Define the input parameters that will be used.
        Params:
            form: this is the form to be populated with sections and params.
        """
        form.addHidden('useGpu', params.BooleanParam, default=True,
                       label="Use GPU for execution",
                       help="This protocol has both CPU and GPU implementation. Choose one.")

        form.addHidden('gpuList', params.StringParam, default='0',
                       label="Choose GPU IDs",
                       help="Comma-separated GPU devices that can be used.")

        form.addSection(label='Input')
        form.addParam('inputOrigin', params.EnumParam, default=0,
                      label='Input origin: ', choices=['Sequence', 'SetOfSequences', 'AtomStruct', 'fasta file'],
                      help='Input origin to add to the set')
        ProtChai._addInputForm(form)

        form.addParam('inputList', params.TextParam, width=100, condition='inputOrigin!=3',
                      default='', label='List of inputs: ',
                      help='The list of input to use for the final output set.')

        form.addParam('file', params.FileParam, condition='inputOrigin == 3',
                      label='Sequence file: ',
                      help='Select the fasta file.')

        group = form.addGroup('Parameters')
        group.addParam('diffusionSamples', params.IntParam, default=5,
                       label='Output models: ',
                       help='Number of diffusion samples (predicted structures) per seed '
                            '(--num-diffusion-samples). OpenFold3 default: 5.')
        group.addParam('msa', params.BooleanParam, default=True,
                       label="Use MSA: ",
                       help='Compute the alignments with the ColabFold MMseqs2 server. Without '
                            'them OpenFold3 folds from the single sequence, which is markedly '
                            'less accurate.')
        group.addParam('useTemplates', params.BooleanParam, default=False,
                       label='Use templates: ',
                       help='Let OpenFold3 search for structural templates. Turned off by '
                            'default, so a prediction depends only on the sequences and the MSA.')
        group.addParam('seeds', params.StringParam, default='42', expertLevel=params.LEVEL_ADVANCED,
                       label='Seeds: ',
                       help='Random seed, so a run can be reproduced. Several comma-separated '
                            'seeds predict the complex that many times, multiplying the number '
                            'of output models.')
        group.addParam('ckptFile', params.StringParam, default='', expertLevel=params.LEVEL_ADVANCED,
                       label='Checkpoint file: ',
                       help='Model weights (--inference-ckpt-path). Leave empty to use the only '
                            '.pt file found in OPENFOLD3_HOME, which is the OpenBind checkpoint '
                            'the installation downloads.')

        form.addParallelSection(threads=4, mpi=1)

    # --------------------------- STEPS functions ------------------------------
    def _insertAllSteps(self):
        if self.inputOrigin.get() == 3:
            self._insertFunctionStep(self.createJsonFromFastaStep)
        else:
            self._insertFunctionStep(self.createInputFileStep)

        self._insertFunctionStep(self.runOpenFold3Step)
        self._insertFunctionStep(self.createOutputStep)

    def createJsonFromFastaStep(self):
        """One chain per fasta record, with the chain ids its header names"""
        fastaPath = os.path.abspath(self.file.get())

        chains = []
        nextChain = iter(string.ascii_uppercase)
        currentHeader, sequenceBuffer = None, ""

        def addChain(header, sequence):
            chainIds = ProtChai.extractChainsFromHeader(self, header)
            if not chainIds:
                chainIds = [next(nextChain)]
            chains.append(self._buildChain(self.guessEntityType(sequence), sequence, chainIds))

        with open(fastaPath) as f:
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    if currentHeader is not None:
                        addChain(currentHeader, sequenceBuffer)
                    currentHeader, sequenceBuffer = line[1:], ""
                else:
                    sequenceBuffer += line

        if currentHeader is not None:
            addChain(currentHeader, sequenceBuffer)

        self._writeQueryJson(chains)

    def createInputFileStep(self):
        """One chain per line of the input list, as the wizard wrote it"""
        chainIdIter = iter(string.ascii_uppercase)
        chains = []

        for inputLine in self.inputList.get().split('\n'):
            if not inputLine.strip():
                continue

            try:
                inpJson = json.loads(inputLine.split(')')[1].strip())
                seqDic = parseFasta(os.path.abspath(inpJson['seqFile']))
                _, sequence = next(iter(seqDic.items()))

                entityType = inpJson.get('entity') or self.guessEntityType(sequence)
                chains.append(self._buildChain(entityType, sequence, [next(chainIdIter)]))
            except Exception as e:
                print(f"Error parsing input line: {e}")

        self._writeQueryJson(chains)

    def runOpenFold3Step(self):
        gpus = self.gpuList.get().split(',') if self.useGpu.get() else []
        args = [f'--query-json "{self.getQueryFile()}"',
                f'--output-dir "{self.getResultsDir()}"',
                f'--inference-ckpt-path "{self.getCheckpoint()}"',
                f'--num-diffusion-samples {self.diffusionSamples.get()}',
                f'--use-msa-server {self.msa.get()}',
                f'--use-templates {self.useTemplates.get()}',
                f'--runner-yaml "{self.writeRunnerYaml(gpus)}"']

        Plugin.runCondaCommand(self, ' '.join(args), OPENFOLD3_DIC,
                               f'{self.getCacheExport()}run_openfold predict',
                               gpuIdx=','.join(gpus) if gpus else None)

    def createOutputStep(self):
        """Every model written, scored by the ranking score of its confidence file"""
        outputSet = SetOfAtomStructs.create(self._getPath())
        self.meanScore, bestSrc = {}, None

        models = self.getModelFiles()
        for cifPath in models:
            modelName = os.path.splitext(os.path.basename(cifPath))[0]
            confFile = cifPath[:-len('_model.cif')] + '_confidences_aggregated.json'
            conf = json.load(open(confFile)) if os.path.exists(confFile) else {}
            self.meanScore[modelName] = conf.get('sample_ranking_score', 0.0)

            atomStruct = AtomStruct(filename=cifPath)
            atomStruct.origin = String('OpenFold3')
            atomStruct.setAttributeValue('score', self.meanScore[modelName])
            outputSet.append(atomStruct)

        self.bestModel = max(self.meanScore, key=self.meanScore.get)
        for cifPath in models:
            if os.path.splitext(os.path.basename(cifPath))[0] == self.bestModel:
                bestSrc = cifPath

        scoreFile = self._getExtraPath("openfold3_scores.txt")
        with open(scoreFile, "w") as f:
            f.write(f"Best Model: {self.bestModel}\n")
            f.write("-" * 30 + "\n")
            for model, score in sorted(self.meanScore.items()):
                f.write(f"{model}: {score:.4f}\n")

        bestStruct = AtomStruct(filename=bestSrc)
        bestStruct.origin = String('OpenFold3')

        self._defineOutputs(
            outputBestAtomStruct=bestStruct,
            outputSetOfAtomStructs=outputSet
        )

    # --------------------------- INFO functions -----------------------------------
    def _summary(self):
        summary = []
        scoreFile = self._getExtraPath("openfold3_scores.txt")

        if os.path.exists(scoreFile):
            with open(scoreFile, "r") as f:
                for line in f.readlines():
                    summary.append(line.strip())

        return summary

    def _methods(self):
        return ['Structures were predicted with OpenFold3 (AlQuraishi Laboratory).']

    def _validate(self):
        validations = []
        if not self.getCheckpoint():
            validations.append('No model weights found: set "Checkpoint file", or leave exactly '
                               'one .pt file in OPENFOLD3_HOME.')
        try:
            self.getSeeds()
        except ValueError:
            validations.append(f'Seeds must be whole numbers separated by commas: {self.seeds.get()}')
        return validations

    def _warnings(self):
        warnings = []
        if not self.msa.get():
            warnings.append('Without an MSA, OpenFold3 folds from the single sequence, which is '
                            'markedly less accurate.')
        return warnings

    # --------------------------- UTILS functions -----------------------------------
    def getQueryFile(self):
        return os.path.abspath(self._getPath('queries.json'))

    def getResultsDir(self):
        """OpenFold3 writes <this>/<query name>/seed_<s>/, one directory per seed"""
        return os.path.abspath(self._getPath('openfold3_results'))

    def getModelFiles(self):
        """Every predicted structure, ordered by seed and then by sample"""
        def order(path):
            fields = os.path.basename(path)[:-len('_model.cif')].split('_')
            return int(fields[-3]), int(fields[-1])

        models = glob.glob(os.path.join(self.getResultsDir(), '*', 'seed_*', '*_model.cif'))
        if not models:
            raise FileNotFoundError(f'No predicted structure found in {self.getResultsDir()}')
        return sorted(models, key=order)

    def getSeeds(self):
        return [int(s) for s in self.seeds.get().split(',') if s.strip()]

    def getCheckpoint(self):
        """The weights to predict with: the given file, or the only .pt in OPENFOLD3_HOME"""
        ckpt = (self.ckptFile.get() or '').strip()
        if ckpt:
            return os.path.abspath(ckpt)
        home = Plugin.getVar(OPENFOLD3_DIC['home'])
        found = sorted(glob.glob(os.path.join(home, '*.pt'))) if home else []
        return found[0] if len(found) == 1 else ''

    def getCacheExport(self):
        """Tie the run to this install: OpenFold3 reads its cache for the default checkpoint
        and for a runner.yml of its own, which ours then overrides. Without it the cache is
        the user's ~/.openfold3, whose settings would leak into the run.

        Through env, not export: runCondaCommand puts CUDA_VISIBLE_DEVICES in front of the
        program, and a variable assignment before "export" never reaches what runs after it."""
        home = Plugin.getVar(OPENFOLD3_DIC['home'])
        return f'env OPENFOLD_CACHE="{home}" ' if home else ''

    def writeRunnerYaml(self, gpus):
        """The settings OpenFold3 takes only from its runner YAML, not from the command line.

        Written as JSON, which is valid YAML, so no yaml module is needed.
        """
        config = {
            'experiment_settings': {'seeds': self.getSeeds(),
                                    # a continued run keeps the predictions already written
                                    'skip_existing': True},
            'pl_trainer_args': {'accelerator': 'gpu' if gpus else 'cpu',
                                'devices': max(len(gpus), 1)},
            'output_writer_settings': {'structure_format': 'cif',
                                       'write_full_confidence_scores': False}}

        runnerYaml = os.path.abspath(self._getPath('runner.yml'))
        with open(runnerYaml, 'w') as f:
            json.dump(config, f, indent=1)
        return runnerYaml

    def guessEntityType(self, sequence):
        """ Guess if a sequence is DNA, RNA or Protein """
        sequence = sequence.upper().strip()

        proteinOnly = re.compile(r'[DEFHIKLMPQRVWY]')

        if proteinOnly.search(sequence):
            return 'protein'

        if 'U' in sequence:
            return 'rna'

        return 'dna'

    def _buildChain(self, entityType, sequence, chainIds):
        """One chain of the query. OpenFold3 names the molecule types in lower case."""
        entityType = (entityType or 'protein').lower()
        if entityType not in ('protein', 'dna', 'rna'):
            entityType = 'protein'

        return {'molecule_type': entityType,
                'chain_ids': list(chainIds),
                'sequence': "".join(sequence.split()).upper()}

    def _writeQueryJson(self, chains):
        """All the chains as a single query, so they are folded as one complex"""
        if not chains:
            raise ValueError('No input sequence could be read')

        query = {'chains': chains, 'use_msas': self.msa.get()}
        with open(self.getQueryFile(), 'w') as f:
            json.dump({'queries': {self.QUERY_NAME: query}}, f, indent=2)
