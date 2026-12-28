# -*- coding: utf-8 -*-
# **************************************************************************
# *
# * Authors:  Blanca Pueche (blanca.pueche@cnb.csic.es)
# *
# * Biocomputing Unit, CNB-CSIC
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
import json
import os

from biofold.protocols import (ProtBoltz, ProtChai, ProtIntelliFold, ProtProtenix,
                               ProtOpenFold3, ProtBoltzCofolding)
from pwem.objects import AtomStruct, Sequence
from pwem.wizards import SelectResidueWizard
from pyworkflow.object import Pointer

from pwchem.wizards.wizard_select_attribute import SelectHeadersLibrary
from pwchem.wizards.wizard_select_chain import SelectChainWizardQT, SelectResidueWizardQT, SelectElementWizard, \
    SelectMultiChainWizard, SelectMultiSeqWizard

SelectMultiChainWizard().addTarget(protocol=ProtBoltzCofolding,
                                   targets=['chains'],
                                   inputs=['inputAtomStruct'],
                                   outputs=['chains'])

SelectMultiSeqWizard().addTarget(protocol=ProtBoltzCofolding,
                                 targets=['chooseSeqs'],
                                 inputs=['inputSetOfSequences'],
                                 outputs=['chooseSeqs'])

SelectHeadersLibrary().addTarget(protocol=ProtBoltzCofolding,
                                 targets=['smilesHeader'],
                                 inputs=[],
                                 outputs=['smilesHeader'])

SelectChainWizardQT().addTarget(protocol=ProtBoltz,
                                targets=['inpChain'],
                                inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet',
                                                         'inputAtomStruct']}],
                                outputs=['inpChain'])

SelectResidueWizardQT().addTarget(protocol=ProtBoltz,
                                  targets=['inpPositions'],
                                  inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet', 'inputAtomStruct']},
                                          'inpChain'],
                                  outputs=['inpPositions'])

SelectChainWizardQT().addTarget(protocol=ProtChai,
                                targets=['inpChain'],
                                inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet',
                                                         'inputAtomStruct']}],
                                outputs=['inpChain'])

SelectResidueWizardQT().addTarget(protocol=ProtChai,
                                  targets=['inpPositions'],
                                  inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet', 'inputAtomStruct']},
                                          'inpChain'],
                                  outputs=['inpPositions'])
SelectChainWizardQT().addTarget(protocol=ProtProtenix,
                                targets=['inpChain'],
                                inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet',
                                                         'inputAtomStruct']}],
                                outputs=['inpChain'])
SelectResidueWizardQT().addTarget(protocol=ProtProtenix,
                                  targets=['inpPositions'],
                                  inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet', 'inputAtomStruct']},
                                          'inpChain'],
                                  outputs=['inpPositions'])
SelectChainWizardQT().addTarget(protocol=ProtIntelliFold,
                                targets=['inpChain'],
                                inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet',
                                                         'inputAtomStruct']}],
                                outputs=['inpChain'])
SelectResidueWizardQT().addTarget(protocol=ProtIntelliFold,
                                  targets=['inpPositions'],
                                  inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet', 'inputAtomStruct']},
                                          'inpChain'],
                                  outputs=['inpPositions'])

SelectChainWizardQT().addTarget(protocol=ProtOpenFold3,
                                targets=['inpChain'],
                                inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet',
                                                         'inputAtomStruct']}],
                                outputs=['inpChain'])
SelectResidueWizardQT().addTarget(protocol=ProtOpenFold3,
                                  targets=['inpPositions'],
                                  inputs=[{'inputOrigin': ['inputSequence', 'inputSequenceFromSet', 'inputAtomStruct']},
                                          'inpChain'],
                                  outputs=['inpPositions'])

SelectElementWizard().addTarget(protocol=ProtBoltz,
                               targets=['inputSequenceFromSet'],
                               inputs=['inputSetOfSequences'],
                               outputs=['inputSequenceFromSet'])

SelectElementWizard().addTarget(protocol=ProtChai,
                               targets=['inputSequenceFromSet'],
                               inputs=['inputSetOfSequences'],
                               outputs=['inputSequenceFromSet'])

SelectElementWizard().addTarget(protocol=ProtIntelliFold,
                               targets=['inputSequenceFromSet'],
                               inputs=['inputSetOfSequences'],
                               outputs=['inputSequenceFromSet'])

SelectElementWizard().addTarget(protocol=ProtProtenix,
                               targets=['inputSequenceFromSet'],
                               inputs=['inputSetOfSequences'],
                               outputs=['inputSequenceFromSet'])

SelectElementWizard().addTarget(protocol=ProtOpenFold3,
                               targets=['inputSequenceFromSet'],
                               inputs=['inputSetOfSequences'],
                               outputs=['inputSequenceFromSet'])

class AddSequenceWizardBoltz(SelectResidueWizard):
    _targets, _inputs, _outputs = [], {}, {}

    def show(self, form, *params):
        protocol = form.protocol
        inputParams, outputParam = self.getInputOutput(form)

        # StructName
        inputObj = getattr(protocol, inputParams[0]).get()
        if isinstance(inputObj, str):
            seqName = inputObj.split('name = ')[1].split(')')[0]

            seqSet = form.protocol.inputSetOfSequences.get()
            realSeq = None

            for seq in seqSet:
                if seq.getName() == seqName or seqName in str(seq):
                    realSeq = seq
                    break
            if realSeq is None:
                raise Exception(f"Sequence {seqName} not found in set")
            inputObj = realSeq

        pdbFile, AS, addPointer = '', False, True
        if issubclass(type(inputObj), str):
            outStr = [inputObj]
            AS, addPointer = True, False
        elif issubclass(type(inputObj), AtomStruct):
            pdbFile = inputObj.getFileName()
            outStr = [os.path.splitext(os.path.basename(pdbFile))[0]]
            AS = True
        elif issubclass(type(inputObj), Sequence):
            outStr = [inputObj.getId().replace("|", "_")]

        if AS:
            # Chain
            chainJson = getattr(protocol, inputParams[1]).get()
            chainId = json.loads(chainJson)['chain']
        else:
            chainJson = ''

        # Positions
        posJson = getattr(protocol, inputParams[2]).get()
        if posJson:
            posIdxs = json.loads(posJson)['index']
            seq = json.loads(posJson)['residues']
            outStr += [posIdxs]
        else:
            outStr += ['FIRST-LAST']
            finalResiduesList = self.getResidues(form, inputObj, chainJson)
            idxs = [json.loads(finalResiduesList[0].get())['index'], json.loads(finalResiduesList[-1].get())['index']]
            seq = self.getSequence(finalResiduesList, idxs)

        chainStr, chainFileId = '', ''
        if AS:
          chainStr = ', "chain": "{}"'.format(chainId)
          chainFileId = '_{}'.format(chainId)

        prevStr = getattr(protocol, outputParam[0]).get()
        lenPrev = len(prevStr.strip().split('\n')) + 1
        if prevStr.strip() == '':
          lenPrev -= 1
        elif not prevStr.endswith('\n'):
          prevStr += '\n'

        cyclic = getattr(protocol, 'cyclic').get()
        val = getattr(protocol, 'entityType').get()
        if val==0: entity = 'protein'
        elif val==1: entity = 'dna'
        else: entity = 'rna'

        seqFile = protocol.getProject().getTmpPath('{}{}_{}.fa'.format(outStr[0], chainFileId, outStr[1]))
        with open(seqFile, 'w') as f:
            f.write('>{}\n{}\n'.format(outStr[0], seq))

        jsonStr = '%s) {"name": "%s"%s, "index": "%s", "seqFile": "%s", "entity": "%s", "cyclic": "%s"}\n' % \
                  (lenPrev, outStr[0], chainStr, outStr[1], seqFile, entity, cyclic)
        form.setVar(outputParam[0], prevStr + jsonStr)


AddSequenceWizardBoltz().addTarget(protocol=ProtBoltz,
                              targets=['addInput'],
                                   inputs=[{'inputOrigin': [
                                       'inputSequence',
                                       'inputSequenceFromSet',
                                       'inputAtomStruct'
                                   ]},
                                       'inpChain',
                                       'inpPositions'],
                              outputs=['inputList', 'inputPointers'])


class AddSequenceWizardBiofold(SelectResidueWizard):
    _targets, _inputs, _outputs = [], {}, {}

    def show(self, form, *params):
        protocol = form.protocol
        inputParams, outputParam = self.getInputOutput(form)

        # StructName
        inputObj = getattr(protocol, inputParams[0]).get()

        if isinstance(inputObj, str):
            seqName = inputObj.split('name = ')[1].split(')')[0]

            seqSet = form.protocol.inputSetOfSequences.get()
            realSeq = None

            for seq in seqSet:
                if seq.getName() == seqName or seqName in str(seq):
                    realSeq = seq
                    break
            if realSeq is None:
                raise Exception(f"Sequence {seqName} not found in set")
            inputObj = realSeq

        pdbFile, AS, addPointer = '', False, True
        if issubclass(type(inputObj), str):
            outStr = [inputObj]
            AS, addPointer = True, False
        elif issubclass(type(inputObj), AtomStruct):
            pdbFile = inputObj.getFileName()
            outStr = [os.path.splitext(os.path.basename(pdbFile))[0]]
            AS = True
        elif issubclass(type(inputObj), Sequence):
            outStr = [inputObj.getId().replace("|", "_")]

        if AS:
            # Chain
            chainJson = getattr(protocol, inputParams[1]).get()
            chainId = json.loads(chainJson)['chain']
        else:
            chainJson = ''

        # Positions
        posJson = getattr(protocol, inputParams[2]).get()
        if posJson:
            posIdxs = json.loads(posJson)['index']
            seq = json.loads(posJson)['residues']
            outStr += [posIdxs]
        else:
            outStr += ['FIRST-LAST']
            finalResiduesList = self.getResidues(form, inputObj, chainJson)
            idxs = [json.loads(finalResiduesList[0].get())['index'], json.loads(finalResiduesList[-1].get())['index']]
            seq = self.getSequence(finalResiduesList, idxs)

        chainStr, chainFileId = '', ''
        if AS:
          chainStr = ', "chain": "{}"'.format(chainId)
          chainFileId = '_{}'.format(chainId)

        prevStr = getattr(protocol, outputParam[0]).get()
        lenPrev = len(prevStr.strip().split('\n')) + 1
        if prevStr.strip() == '':
          lenPrev -= 1
        elif not prevStr.endswith('\n'):
          prevStr += '\n'

        val = getattr(protocol, 'entityType').get()
        if val==0: entity = 'protein'
        elif val==1: entity = 'dna'
        else: entity = 'rna'

        seqFile = protocol.getProject().getTmpPath('{}{}_{}.fa'.format(outStr[0], chainFileId, outStr[1]))
        with open(seqFile, 'w') as f:
            f.write('>{}\n{}\n'.format(outStr[0], seq))

        jsonStr = '%s) {"name": "%s"%s, "index": "%s", "seqFile": "%s", "entity": "%s"}\n' % \
                  (lenPrev, outStr[0], chainStr, outStr[1], seqFile, entity)
        form.setVar(outputParam[0], prevStr + jsonStr)


AddSequenceWizardBiofold().addTarget(protocol=ProtChai,
                                     targets=['addInput'],
                                     inputs=[{'inputOrigin': [
                                         'inputSequence',
                                         'inputSequenceFromSet',
                                         'inputAtomStruct'
                                     ]},
                                         'inpChain',
                                         'inpPositions'],
                                     outputs=['inputList', 'inputPointers'])
AddSequenceWizardBiofold().addTarget(protocol=ProtIntelliFold,
                                     targets=['addInput'],
                                     inputs=[{'inputOrigin': [
                                         'inputSequence',
                                         'inputSequenceFromSet',
                                         'inputAtomStruct'
                                     ]},
                                         'inpChain',
                                         'inpPositions'],
                                     outputs=['inputList', 'inputPointers'])
AddSequenceWizardBiofold().addTarget(protocol=ProtProtenix,
                                     targets=['addInput'],
                                     inputs=[{'inputOrigin': [
                                         'inputSequence',
                                         'inputSequenceFromSet',
                                         'inputAtomStruct'
                                     ]},
                                         'inpChain',
                                         'inpPositions'],
                                     outputs=['inputList', 'inputPointers'])
AddSequenceWizardBiofold().addTarget(protocol=ProtOpenFold3,
                                     targets=['addInput'],
                                     inputs=[{'inputOrigin': [
                                         'inputSequence',
                                         'inputSequenceFromSet',
                                         'inputAtomStruct'
                                     ]},
                                         'inpChain',
                                         'inpPositions'],
                                     outputs=['inputList', 'inputPointers'])