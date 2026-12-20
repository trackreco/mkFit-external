"""Attaches CmsJuice's writer of the event file to a cmsRun job, with the modules that fill it.

    from CmsJuice.MkFit.customizeJuice import customizeJuice
    process = customizeJuice(process, 'juice.root', truth = ['tp', 'ntuple', 'sim'], origin = True,
                             pileup = 'playback', playbackLFNs = 'pu-lfns.txt')

The service MkFitJuiceWriter writes one ROOT file of RNTuples per job (MkFit/interface/JuiceWriter.h): what the modules
below give it and, in a build with -DMKFIT_TRACE, the trace of every MkFitProducer. Each module sits on an EndPath of
its own, appended to the schedule in the order 'tp', inputs, origin, 'ntuple', 'sim'. The defaults of the truth modules
are the offline initialStep's.

fileName         the output file
mkFitProducer    the MkFitProducer whose event the modules record; default hltInitialStepTrackCandidatesMkFit if the
                 process has it, else initialStepTrackCandidatesMkFit
inputs           MkFitJuiceInputs: the producer's hits (from its own parameters), the beam spot of its EventOfHits'
                 producer (inputBeamSpot), its seeds before cleaning as InputSeeds (inputSeeds), its output tracks
                 after its duplicate cleaner as OutputTracks, its settings and its iteration JSON's md5 as
                 ModuleConfig, the dead bins and the geometry, stamped geometryVersion. The writer numbers each
                 event's hits by their position in Hits, so the truth, the hit origin and the trace need the inputs
truth            the truth sources, any of
                   'tp'      MkFitJuiceTruthTP: TrackingParticles (in time) and the cluster association, with the
                             tracking ntuple's truth modules
                   'ntuple'  MkFitJuiceTruthNtuple: what the tracking ntuple and writeMemoryFile give a standalone
                             sample, as source ntupleSource; ntupleHighTof, with pileup, the order of the two HighTof
                             sim hit collections after the LowTof ones ('BE' barrel first, 'EB' endcap first; without
                             pileup barrel first); it reads generalTracks, so the job must run every iteration
                   'sim'     MkFitJuiceTruthSim: from the SimTracks, sim hits and digi-sim links, as source simSource
                             and, with the ancestor rule, simAncestor ('' for none); its SimTrackMap names the
                             TrackingParticles of 'tp' and 'ntuple' when they are on
seeds            the TrajectorySeeds of the truth modules (default initialStepSeeds)
origin           MkFitJuiceHitOrigin: the origin of each hit's charge (own, secondary, pileup); originPrint,
                 originStride, originUnmatched, originPileupPrint, originLinkIndex as its parameters
pileup           where the pileup's sim hits, SimTracks and SimVertices come from, for origin, 'ntuple' and 'sim':
                   'playback'  replayed in this job from the input's playback record (mix::HLT), with the pileup
                               GEN-SIM files listed in playbackLFNs (one LFN per line, in the order of the mixing)
                   'input'     the input file holds them, written by a playback job (process PUPLAY)
                   'none'      no pileup: the signal collections (g4SimHits)
printDigest, compression, maxPageSize, writerThreads   the writer's parameters (the last three: None for its default)

customizeJuice prints the main settings of what it attaches in lines starting with MKFIT...CFG.
"""

import FWCore.ParameterSet.Config as cms

_tkInst = ['TrackerHitsPixelBarrelLowTof', 'TrackerHitsPixelBarrelHighTof',
           'TrackerHitsPixelEndcapLowTof', 'TrackerHitsPixelEndcapHighTof']


def _endPath(process, name, module, task = None):
    setattr(process, name, cms.EndPath(module, task) if task is not None else cms.EndPath(module))
    process.schedule.append(getattr(process, name))


def customizeJuice(process, fileName, mkFitProducer = None, inputs = True, inputBeamSpot = True, inputSeeds = True,
                   geometryVersion = 'Run4D121', truth = (), seeds = 'initialStepSeeds', ntupleSource = 'ntuple',
                   ntupleHighTof = 'BE', ntupleDump = '', simSource = 'sim', simAncestor = 'simanc',
                   simMinOwnShare = 0., simDump = '', origin = False, originPrint = 0, originStride = 1,
                   originUnmatched = 0, originPileupPrint = 0, originLinkIndex = 'auto', pileup = 'none',
                   playbackLFNs = None, printDigest = False, compression = None, maxPageSize = None,
                   writerThreads = None):
    truth = list(truth)
    for t in truth:
        if t not in ('tp', 'ntuple', 'sim'):
            raise ValueError("customizeJuice: unknown truth source '%s' (tp, ntuple, sim)" % t)
    if pileup not in ('playback', 'input', 'none'):
        raise ValueError("customizeJuice: pileup must be 'playback', 'input' or 'none', not '%s'" % pileup)
    if pileup == 'playback' and not playbackLFNs:
        raise ValueError("customizeJuice: pileup = 'playback' needs playbackLFNs")
    if mkFitProducer is None:
        mkFitProducer = ('hltInitialStepTrackCandidatesMkFit' if hasattr(process, 'hltInitialStepTrackCandidatesMkFit')
                         else 'initialStepTrackCandidatesMkFit')
    prod = getattr(process, mkFitProducer)

    # The writer service.
    process.MkFitJuiceWriter = cms.Service('MkFitJuiceWriter',
        fileName = cms.untracked.string(fileName),
        printDigest = cms.untracked.bool(printDigest))
    if hasattr(process, 'MessageLogger'):
        process.MessageLogger.cerr.MkFitJuiceWriter = cms.untracked.PSet(limit = cms.untracked.int32(100))
    for par, value, typ in (('compression', compression, cms.untracked.int32),
                            ('maxPageSize', maxPageSize, cms.untracked.uint32),
                            ('writerThreads', writerThreads, cms.untracked.int32)):
        if value is not None:
            setattr(process.MkFitJuiceWriter, par, typ(int(value)))

    # Truth source "tp": TrackingParticles in time, with the tracking ntuple's truth modules.
    if 'tp' in truth:
        from SimTracker.TrackerHitAssociation.tpClusterProducer_cfi import tpClusterProducer as _tpClusterProducer
        from SimTracker.TrackAssociatorProducers.quickTrackAssociatorByHits_cfi import quickTrackAssociatorByHits as _qa
        from CommonTools.RecoAlgos.trackingParticleRefSelector_cfi import trackingParticleRefSelector as _tpRefSel
        from Validation.RecoTrack.trajectorySeedTracks_cfi import trajectorySeedTracks as _seedTracks
        process.tpClusterProducer = _tpClusterProducer.clone()
        process.quickTrackAssociatorByHits = _qa.clone()
        # As Validation/RecoTrack/python/trackingNtuple_cff.py.
        process.trackingParticlesIntime = _tpRefSel.clone(signalOnly = False, intimeOnly = True, chargedOnly = False,
                                                          tip = 1e5, lip = 1e5, minRapidity = -10, maxRapidity = 10,
                                                          ptMin = 0)
        setattr(process, 'seedTracks' + seeds, _seedTracks.clone(src = seeds))
        process.mkFitTraceTruth = cms.EDAnalyzer('MkFitJuiceTruthTP',
            mkFitProducer = cms.string(mkFitProducer),
            pixelHits = cms.InputTag(prod.pixelHits.value()),
            stripHits = cms.InputTag(prod.stripHits.value()),
            seeds = cms.InputTag(seeds),
            seedTracks = cms.InputTag('seedTracks' + seeds),
            trackAssociator = cms.InputTag('quickTrackAssociatorByHits'),
            trackingParticles = cms.InputTag('trackingParticlesIntime'),
            clusterTPMap = cms.InputTag('tpClusterProducer'),
            pixelSimLink = cms.InputTag('simSiPixelDigis', 'Pixel'),
            phase2OTSimLink = cms.InputTag('simSiPixelDigis', 'Tracker'))
        process.mkFitTraceTruthTask = cms.Task(process.tpClusterProducer, process.quickTrackAssociatorByHits,
                                               process.trackingParticlesIntime, getattr(process, 'seedTracks' + seeds))
        _endPath(process, 'mkFitTraceTruthEndPath', process.mkFitTraceTruth, process.mkFitTraceTruthTask)
        print('MKFITTRUTHCFG tpClusterProducer pixelSimLinkSrc=%s phase2OTSimLinkSrc=%s trackingParticleSrc=%s' % (
            process.tpClusterProducer.pixelSimLinkSrc.value(), process.tpClusterProducer.phase2OTSimLinkSrc.value(),
            process.tpClusterProducer.trackingParticleSrc.value()))

    # mkFit's inputs: hits, beam spot, dead bins, geometry, the seeds before cleaning.
    if inputs:
        eoh = getattr(process, cms.InputTag(prod.eventOfHits.value()).getModuleLabel())
        process.mkFitTraceInputs = cms.EDAnalyzer('MkFitJuiceInputs',
            mkFitProducer = cms.string(mkFitProducer),
            pixelHits = cms.InputTag(prod.pixelHits.value()),
            stripHits = cms.InputTag(prod.stripHits.value()),
            eventOfHits = cms.InputTag(prod.eventOfHits.value()),
            beamSpot = cms.InputTag(eoh.beamSpot.value() if inputBeamSpot else ''),
            seeds = cms.InputTag(prod.seeds.value() if inputSeeds else ''),
            geometryVersion = cms.string(geometryVersion))
        _endPath(process, 'mkFitTraceInputsEndPath', process.mkFitTraceInputs)
        print('MKFITINPUTSCFG mkFitProducer=%s pixelHits=%s stripHits=%s eventOfHits=%s beamSpot=%s seeds=%s '
              'geometryVersion=%s' % (
            process.mkFitTraceInputs.mkFitProducer.value(), process.mkFitTraceInputs.pixelHits.value(),
            process.mkFitTraceInputs.stripHits.value(), process.mkFitTraceInputs.eventOfHits.value(),
            process.mkFitTraceInputs.beamSpot.value(), process.mkFitTraceInputs.seeds.value(),
            process.mkFitTraceInputs.geometryVersion.value()))

    # The origin of each hit's charge.
    if origin:
        tps = 'trackingParticlesIntime' if hasattr(process, 'trackingParticlesIntime') else ''
        process.mkFitTraceHitOrigin = cms.EDAnalyzer('MkFitJuiceHitOrigin',
            mkFitProducer = cms.string(mkFitProducer),
            pixelHits = cms.InputTag(prod.pixelHits.value()),
            stripHits = cms.InputTag(prod.stripHits.value()),
            pixelSimLink = cms.InputTag('simSiPixelDigis', 'Pixel'),
            phase2OTSimLink = cms.InputTag('simSiPixelDigis', 'Tracker'),
            simHits = cms.VInputTag(cms.InputTag('g4SimHits', 'TrackerHitsPixelBarrelLowTof'),
                                    cms.InputTag('g4SimHits', 'TrackerHitsPixelBarrelHighTof'),
                                    cms.InputTag('g4SimHits', 'TrackerHitsPixelEndcapLowTof'),
                                    cms.InputTag('g4SimHits', 'TrackerHitsPixelEndcapHighTof')),
            simTracks = cms.InputTag('g4SimHits'),
            simVertices = cms.InputTag('g4SimHits'),
            trackingParticles = cms.InputTag(tps),
            printSecondary = cms.untracked.int32(originPrint),
            printStride = cms.untracked.int32(originStride),
            printUnmatched = cms.untracked.int32(originUnmatched),
            linkIndex = cms.string(originLinkIndex))
        _endPath(process, 'mkFitTraceHitOriginEndPath', process.mkFitTraceHitOrigin)
        print('MKFITORIGINCFG mkFitProducer=%s pixelHits=%s stripHits=%s trackingParticles=%s linkIndex=%s' % (
            process.mkFitTraceHitOrigin.mkFitProducer.value(), process.mkFitTraceHitOrigin.pixelHits.value(),
            process.mkFitTraceHitOrigin.stripHits.value(), tps, process.mkFitTraceHitOrigin.linkIndex.value()))
        process.mkFitTraceHitOrigin.printPileupSecondary = cms.untracked.int32(originPileupPrint)
        if pileup != 'none':
            # The pileup's sim hits, SimTracks and SimVertices, as vectors (MkFitJuiceCrossingFrame*), and the two
            # playback records to compare: the input's and the replay's.
            process.mkFitTraceHitOrigin.pileupSimHits = cms.VInputTag(
                [cms.InputTag('mkFitTracePuSimHits', t.getModuleLabel() + t.getProductInstanceLabel())
                 for t in process.mkFitTraceHitOrigin.simHits])
            process.mkFitTraceHitOrigin.pileupSimTracks = cms.InputTag('mkFitTracePuSimTracks', 'g4SimHits')
            process.mkFitTraceHitOrigin.pileupSimVertices = cms.InputTag('mkFitTracePuSimVertices', 'g4SimHits')
            process.mkFitTraceHitOrigin.playbackInfo = cms.VInputTag(
                cms.InputTag('mix', '', 'HLT'),
                cms.InputTag('mixPlayback', '', process.name_()) if pileup == 'playback'
                else cms.InputTag('mix', '', 'PUPLAY'))
        print('MKFITORIGINPUCFG pileupSimHits=%s pileupSimTracks=%s pileupSimVertices=%s playbackInfo=%s' % (
            [t.value() for t in getattr(process.mkFitTraceHitOrigin, 'pileupSimHits', cms.VInputTag())],
            getattr(process.mkFitTraceHitOrigin, 'pileupSimTracks', cms.InputTag('')).value(),
            getattr(process.mkFitTraceHitOrigin, 'pileupSimVertices', cms.InputTag('')).value(),
            [t.value() for t in getattr(process.mkFitTraceHitOrigin, 'playbackInfo', cms.VInputTag())]))

    # Truth source "ntuple": the tracking ntuple's truth (customiseTrackingNtuple + extendedContent) and
    # writeMemoryFile's selections.
    if 'ntuple' in truth:
        from SimGeneral.TrackingAnalysis.simHitTPAssociation_cfi import simHitTPAssocProducer as _shtp
        from CommonTools.RecoAlgos.trackingParticleRefSelector_cfi import trackingParticleRefSelector as _tpRefSel
        from SimTracker.TrackerHitAssociation.tpClusterProducer_cfi import tpClusterProducer as _tpcp
        from SimTracker.TrackAssociatorProducers.quickTrackAssociatorByHits_cfi import quickTrackAssociatorByHits as _qa
        if not hasattr(process, 'tpClusterProducer'):
            process.tpClusterProducer = _tpcp.clone()
        if not hasattr(process, 'quickTrackAssociatorByHits'):
            process.quickTrackAssociatorByHits = _qa.clone()
        # The ntuple's TrackingParticle selection (trackingNtuple_cff.py) with extendedContent's intimeOnly = False.
        process.trackingParticlesNtuple = _tpRefSel.clone(signalOnly = False, intimeOnly = False, chargedOnly = False,
                                                          tip = 1e5, lip = 1e5, minRapidity = -10, maxRapidity = 10,
                                                          ptMin = 0)
        # customiseTrackingNtuple: the association on the sim hit vectors (signal, then pileup), the phase-2 LowTof
        # sources first; extendedContent appends the HighTof ones.
        ht = {'BE': ['Barrel', 'Endcap'], 'EB': ['Endcap', 'Barrel']}[ntupleHighTof]
        if pileup == 'none':
            ntHits = cms.VInputTag([cms.InputTag('g4SimHits', i) for i in (
                'TrackerHitsPixelBarrelLowTof', 'TrackerHitsPixelEndcapLowTof',
                'TrackerHitsPixelBarrelHighTof', 'TrackerHitsPixelEndcapHighTof')])
        else:
            inst = (['g4SimHitsTrackerHitsPixelBarrelLowTof', 'g4SimHitsTrackerHitsPixelEndcapLowTof'] +
                    ['g4SimHitsTrackerHitsPixel%sHighTof' % p for p in ht])
            ntHits = cms.VInputTag([cms.InputTag('mkFitTracePuSimHits', i) for i in inst])
        process.simHitTPAssocNtuple = _shtp.clone(simHitSrc = ntHits,
                                                  trackingParticleSrc = cms.InputTag('mix', 'MergedTrackTruth'))
        process.mkFitTraceTruthNtuple = cms.EDAnalyzer('MkFitJuiceTruthNtuple',
            mkFitProducer = cms.string(mkFitProducer),
            source = cms.string(ntupleSource),
            pixelHits = cms.InputTag(prod.pixelHits.value()),
            stripHits = cms.InputTag(prod.stripHits.value()),
            seeds = cms.InputTag(seeds),
            tracks = cms.InputTag('generalTracks'),
            trackAssociator = cms.InputTag('quickTrackAssociatorByHits'),
            trackingParticles = cms.InputTag('trackingParticlesNtuple'),
            simHitTPMap = cms.InputTag('simHitTPAssocNtuple'),
            clusterTPMap = cms.InputTag('tpClusterProducer'),
            pixelSimLink = cms.InputTag('simSiPixelDigis', 'Pixel'),
            phase2OTSimLink = cms.InputTag('simSiPixelDigis', 'Tracker'),
            simHits = ntHits,
            keepEleSimHits = cms.bool(True),
            linkIndex = cms.string('auto'),
            dumpPrefix = cms.untracked.string(ntupleDump))
        process.mkFitTraceTruthNtupleTask = cms.Task(process.tpClusterProducer, process.quickTrackAssociatorByHits,
                                                     process.trackingParticlesNtuple, process.simHitTPAssocNtuple)
        _endPath(process, 'mkFitTraceTruthNtupleEndPath', process.mkFitTraceTruthNtuple,
                 process.mkFitTraceTruthNtupleTask)
        print('MKFITNTUPLECFG source=%s simHitSrc=%s trackingParticles=%s tracks=%s dump=%s' % (
            process.mkFitTraceTruthNtuple.source.value(), [t.value() for t in process.simHitTPAssocNtuple.simHitSrc],
            process.mkFitTraceTruthNtuple.trackingParticles.value(), process.mkFitTraceTruthNtuple.tracks.value(),
            process.mkFitTraceTruthNtuple.dumpPrefix.value()))

    # Truth source "sim" (and simAncestor): from the SimTracks, SimVertices, sim hits and digi-sim links.
    if 'sim' in truth:
        tpsrc = []
        if hasattr(process, 'trackingParticlesIntime'):
            tpsrc.append(cms.PSet(name = cms.string('tp'), trackingParticles = cms.InputTag('trackingParticlesIntime')))
        if hasattr(process, 'trackingParticlesNtuple'):
            tpsrc.append(cms.PSet(name = cms.string('ntuple'),
                                  trackingParticles = cms.InputTag('trackingParticlesNtuple')))
        if pileup == 'none':
            simHits = cms.VInputTag([cms.InputTag('g4SimHits', i) for i in _tkInst])
            simTracks, simVertices = cms.InputTag('g4SimHits'), cms.InputTag('g4SimHits')
        else:
            simHits = cms.VInputTag([cms.InputTag('mkFitTracePuSimHits', 'g4SimHits' + i) for i in _tkInst])
            simTracks = cms.InputTag('mkFitTracePuSimTracks', 'g4SimHits')
            simVertices = cms.InputTag('mkFitTracePuSimVertices', 'g4SimHits')
        process.mkFitTraceTruthSim = cms.EDAnalyzer('MkFitJuiceTruthSim',
            mkFitProducer = cms.string(mkFitProducer),
            source = cms.string(simSource),
            sourceAncestor = cms.string(simAncestor),
            pixelHits = cms.InputTag(prod.pixelHits.value()),
            stripHits = cms.InputTag(prod.stripHits.value()),
            seeds = cms.InputTag(seeds),
            pixelSimLink = cms.InputTag('simSiPixelDigis', 'Pixel'),
            phase2OTSimLink = cms.InputTag('simSiPixelDigis', 'Tracker'),
            simHits = simHits,
            simTracks = simTracks,
            simVertices = simVertices,
            tpSources = cms.VPSet(tpsrc),
            chi2Source = cms.string('ntuple' if hasattr(process, 'trackingParticlesNtuple') else ''),
            tracks = cms.InputTag('generalTracks'),
            trackAssociator = cms.InputTag('quickTrackAssociatorByHits'),
            minOwnShare = cms.double(simMinOwnShare),
            linkIndex = cms.string('auto'),
            dumpPrefix = cms.untracked.string(simDump))
        task = [getattr(process, m) for m in ('tpClusterProducer', 'quickTrackAssociatorByHits',
                                              'trackingParticlesIntime', 'trackingParticlesNtuple')
                if hasattr(process, m)]
        process.mkFitTraceTruthSimTask = cms.Task(*task)
        _endPath(process, 'mkFitTraceTruthSimEndPath', process.mkFitTraceTruthSim, process.mkFitTraceTruthSimTask)
        print('MKFITSIMCFG source=%s sourceAncestor=%s simHits=%s tpSources=%s chi2Source=%s minOwnShare=%g dump=%s' % (
            process.mkFitTraceTruthSim.source.value(), process.mkFitTraceTruthSim.sourceAncestor.value(),
            [t.value() for t in process.mkFitTraceTruthSim.simHits],
            [(p.name.value(), p.trackingParticles.value()) for p in process.mkFitTraceTruthSim.tpSources],
            process.mkFitTraceTruthSim.chi2Source.value(), process.mkFitTraceTruthSim.minOwnShare.value(),
            process.mkFitTraceTruthSim.dumpPrefix.value()))

    # The pileup mixing replayed in this job from the input's playback record (mix::HLT): only the four tracker sim
    # hit collections, the SimTracks and the SimVertices, no digitizer; MkFitJuiceCrossingFrame* copy the crossing
    # frames into vectors. Labelled mixPlayback, not mix: the reconstruction's EDAliases of the digitizers' products
    # name the label mix and fail once a module of that label is scheduled; LabelPlayback = 'mix' makes it read the
    # file's record.
    if pileup == 'playback':
        from SimGeneral.MixingModule.mix_POISSON_average_cfi import mix as _mixPOISSON
        process.mixPlayback = _mixPOISSON.clone(
            minBunch = -3, maxBunch = 3, bunchspace = 25,
            playback = True,
            LabelPlayback = cms.string('mix'),
            digitizers = cms.PSet(),
            mixObjects = cms.PSet(
                mixSH = cms.PSet(type = cms.string('PSimHit'),
                                 input = cms.VInputTag([cms.InputTag('g4SimHits', i) for i in _tkInst]),
                                 subdets = cms.vstring(_tkInst),
                                 crossingFrames = cms.untracked.vstring(_tkInst)),
                mixTracks = cms.PSet(type = cms.string('SimTrack'),
                                     input = cms.VInputTag(cms.InputTag('g4SimHits')),
                                     makeCrossingFrame = cms.untracked.bool(True)),
                mixVertices = cms.PSet(type = cms.string('SimVertex'),
                                       input = cms.VInputTag(cms.InputTag('g4SimHits')),
                                       makeCrossingFrame = cms.untracked.bool(True))))
        process.mixPlayback.input.nbPileupEvents.averageNumber = 200.
        with open(playbackLFNs) as f:
            process.mixPlayback.input.fileNames = cms.untracked.vstring([l.strip() for l in f if l.strip()])
        process.mkFitTracePuSimHits = cms.EDProducer('MkFitJuiceCrossingFramePSimHits',
            src = cms.VInputTag([cms.InputTag('mixPlayback', 'g4SimHits' + i) for i in _tkInst]))
        process.mkFitTracePuSimTracks = cms.EDProducer('MkFitJuiceCrossingFrameSimTracks',
            src = cms.VInputTag(cms.InputTag('mixPlayback', 'g4SimHits')))
        process.mkFitTracePuSimVertices = cms.EDProducer('MkFitJuiceCrossingFrameSimVertices',
            src = cms.VInputTag(cms.InputTag('mixPlayback', 'g4SimHits')))
        process.mkFitTracePlaybackTask = cms.Task(process.mixPlayback, process.mkFitTracePuSimHits,
                                                  process.mkFitTracePuSimTracks, process.mkFitTracePuSimVertices)
        process.schedule.associate(process.mkFitTracePlaybackTask)
        print('MKFITPLAYBACKCFG lfns=%s (%d files) minBunch=%d maxBunch=%d bunchspace=%d playbackInfo=%s' % (
            playbackLFNs, len(process.mixPlayback.input.fileNames), process.mixPlayback.minBunch.value(),
            process.mixPlayback.maxBunch.value(), process.mixPlayback.bunchspace.value(),
            [t.value() for t in getattr(getattr(process, 'mkFitTraceHitOrigin', cms.PSet()), 'playbackInfo',
                                        cms.VInputTag())]))

    return process
