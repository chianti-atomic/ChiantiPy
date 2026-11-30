from datetime import datetime
import copy
import multiprocessing as mp

import numpy as np

import ChiantiPy

import ChiantiPy.tools.data as chdata
import ChiantiPy.tools.util as util
import ChiantiPy.tools.filters as chfilters
import ChiantiPy.tools.io as chio
from ChiantiPy.base import ionTrails
from ChiantiPy.base import specTrails
import ChiantiPy.tools.mputil as mputil


class mspectrum(ionTrails, specTrails):
    """
    this is the multiprocessing version of spectrum
    set proc to the desired number of processors, default=3

    Calculate the emission spectrum as a function of temperature and density.

    temperature and density can be arrays but, unless the size of either is one (1),
    the two must have the same size

    the returned spectrum will be convolved with a filter of the specified width on the
    specified wavelength array

    the default filter is gaussianR with a resolving power of 100.  Other filters,
    such as gaussian, box and lorentz, are available in chianti.filters.  When using the box filter,
    the width should equal the wavelength interval to keep the units of the continuum and line
    spectrum the same.

    A selection of elements can be make with elementList a list containing the names of elements
    that are desired to be included, e.g., ['fe','ni']

    A selection of ions can be make with ionList containing the names of
    the desired lines in Chianti notation, i.e. C VI = c_6

    Both elementList and ionList can not be specified at the same time

    a minimum abundance can be specified so that the calculation can be speeded up by excluding
    elements with a low abundance. With solar photospheric abundances -

    setting minAbund = 1.e-4 will include H, He, C, O, Ne
    setting minAbund = 2.e-5 adds  N, Mg, Si, S, Fe
    setting minAbund = 1.e-6 adds  Na, Al, Ar, Ca, Ni

    Setting em will multiply the spectrum at each temperature by the value of em.

    em [for emission measure], can be a float or an array of the same length as the
    temperature/density.

    allLines = 1 will include lines with either theoretical or observed wavelengths.  allLines=0 will
    include only those lines with observed wavelengths

    proc, the number of processors to use

    timeout,   a small but non-zero value seems to be necessary
    keepIons:  set this to keep the ion instances that have been calculated in a dictionary
    self.IonInstances with the keywords being the CHIANTI-style ion names

    abundance: to select a particular set of abundances, set abundance to the name of a
    CHIANTI abundance file, without the '.abund' suffix, e.g. 'sun_photospheric_1998_grevesse'

    If set to a blank (''), a gui selection menu will popup and allow the selection of an
    set of abundances

    """
    def __init__(self, temperature, eDensity, wavelength, filter=(chfilters.gaussianR, 1000.), label=False,
        elementList = None, ionList = None, minAbund=None, keepIons=False, abundance=None,  doLines=True,
        doContinuum=True, allLines = True, em=None,  proc=3, verbose = False,  timeout=0.1):
        """

        :param temperature: the temperature(s) in K
        :type temperature: `float`, `list`, `ndarray`

        :param eDensity: electron density in :math:`\\mathrm{cm^{-3}}`
        :type eDensity: `float`, `list`, `ndarray`

        :param wavelength: array of  wavelengths, generally in Angstroms
        :type wavelength: `list`, `ndarray`

        :param filter: list containing the filter function and parameters, defaults to (chfilters.gaussianR, 1000.)
        :type filter: list, optional

        :param label: DESCRIPTION, defaults to 0
        :type label: TYPE, optional

        :param elementList:   list of elements to include, such as 'fe', 'ne', 's', defaults to None
        :type elementList: `list`, optional

        :param ionList: list of ions to include, such as 'fe_16', 'ne_4', defaults to None
        :type ionList: `list`, optional

        :param minAbund: the minimum abundance of elements ot include (relative to H), defaults to None
        :type minAbund: float, optional

        :param keepIons: whether or not to keep the ions created, defaults to 0
        :type keepIons: `bool1, optional

        :param abundance: the abundance file to use, defaults to None
        :type abundance: str, optional

        :param doLines: whether or not to calculate the spectral lines, defaults to True
        :type doLines: `bool`, optional

        :param doContinuum: whether to calculate the continuum, defaults to True
        :type doContinuum: `bool`, optional

        :param allLines: to include all lines, even the 'unobserved', defaults to True
        :type allLines: `bool`, optional

        :param em: the value of the emission measure, defaults to None
        :type em: `float`, `list`, `ndarray`, optional

        :param proc: the number of processor cores to use, defaults to 3
        :type proc: `int`, optional

        :param verbose: whether to print messages to the terminal, defaults to False
        :type verbose: `bool`, optional

        :param timeout: used in the multiprocessing module, defaults to 0.1
        :type timeout: float, optional

        """
        #
        wavelength = np.atleast_1d(wavelength)
        if wavelength.size < 2:
            print(' wavelength must have at least two values, current length %3i'%(wavelength.size))
            return
        t1 = datetime.now()
        # creates Intensity dict from first ion calculated

        setupIntensity = False
        #
        self.Defaults = chdata.Defaults
        #
        if doContinuum and self.Defaults['wavelength'] != 'angstrom':
            print(' the continuum can only be calculated for wavelengths in angstroms')
            print(' set doContuum = False to continue')
            return

        self.argCheck(temperature=temperature, eDensity=eDensity, pDensity=None, em=em,  verbose=False)

        nTempDens = self.NTempDens

        self.Labels = util.units(chdata.Defaults)

        xlabel = self.Labels['xlabel']
        ylabel = self.Labels['spectrumYlabel']

        if np.array_equal(self.Em, np.ones_like(self.Em)):
            ylabel += '($\\int\\,$ N$_e\\,$N$_H\\,$d${\\it l}$)$^{-1}$'
        #
        #
        self.AllLines = allLines
        self.MinAbund = minAbund
        #
        if abundance is not None:
            ab = chio.abundanceRead(abundance)
            abundAll = ab['abundance']
            self.AbundanceName = abundance
        else:
            self.AbundanceName = self.Defaults['abundfile']
            abundAll = chdata.Abundance[self.AbundanceName]['abundance']

        # needed by ionGate
        self.Abundance = abundAll
        self.AbundAll = abundAll
        #
        wavelength = np.asarray(wavelength)
        nWvl = wavelength.size
        self.Wavelength = wavelength
        self.WvlRange = [wavelength[0],  wavelength[-1]]
        #
        proc = min([proc, mp.cpu_count()])
        #
        if doContinuum:
            freeFree = np.zeros((nTempDens, nWvl), np.float64).squeeze()
            freeBound = np.zeros((nTempDens, nWvl), np.float64).squeeze()
        if doLines:
            lineSpectrum = np.zeros((nTempDens, nWvl), np.float64).squeeze()
            if doContinuum:
                twoPhoton = np.zeros((nTempDens, nWvl), np.float64).squeeze()
        total = np.zeros((nTempDens, nWvl), np.float64).squeeze()


        #
        if doContinuum:
            #  free-free multiprocessing setup
            ffWorkerQ = mp.Queue()
            ffDoneQ = mp.Queue()
            #
            #  free-bound multiprocessing setup
            #
            fbWorkerQ = mp.Queue()
            fbDoneQ = mp.Queue()
        #
        self.IonsCalculated = []
        if doLines:
        #  ion multiprocessing setup
            ionWorkerQ = mp.Queue()
            ionDoneQ = mp.Queue()
            #
            if keepIons:
                if doLines:
                    self.IonInstances = {}
            self.Finished = []
        #

        self.ionGate(elementList = elementList, ionList = ionList, minAbund=minAbund, doLines=doLines,
            doContinuum=doContinuum, verbose = False)
        #
        if doContinuum:
            ff_z = []
            for akey in self.Todo:
                if 'ff' in self.Todo[akey]:
                    aname = akey
                    nameDict = util.convertName(aname)
                    Z = nameDict['Z']
                    ff_z.append(Z)
            self.Ff_todo = list(set(ff_z))

#        calculate free-free for each element
            for akey in self.Ff_todo:
                Z = int(akey)
                abundance = self.Abundance[Z - 1]
                ffWorkerQ.put((Z, temperature, wavelength, abundance, em))
        for akey in sorted(self.Todo.keys()):
            lbl = ''
            zStuff = util.convertName(akey)
            Z = zStuff['Z']
            abundance = self.Abundance[Z - 1]
            if doContinuum:
                if 'fb' in self.Todo[akey]:
                    fbWorkerQ.put((akey, temperature, wavelength, abundance, em))
                    lbl += 'fb '
            if doLines:
                if 'line' in self.Todo[akey]:
                    ionWorkerQ.put((akey, temperature, eDensity, wavelength, filter, allLines,
                        abundance, em, doContinuum))
                    lbl += 'line'
            if verbose:
                print(' doing ion %s for the following processes %s'%(akey, lbl))
        #
        if doContinuum:
            ffWorkerQSize = ffWorkerQ.qsize()
            fbWorkerQSize = fbWorkerQ.qsize()
        if doLines:
            ionWorkerQSize = ionWorkerQ.qsize()

        nCores = mp.cpu_count()
        proc = min(proc,  nCores)
        if verbose:
            print('# of processors/cores = %i'%(proc))
        if doContinuum:
            ffProcesses = []
            for i in range(proc):
                p = mp.Process(target=mputil.doFfQ, args=(ffWorkerQ, ffDoneQ))
                p.start()
                ffProcesses.append(p)
    #       timeout is not necessary
            for p in ffProcesses:
                if p.is_alive():
                    p.join(timeout=timeout)
            #
            for iff in range(ffWorkerQSize):
                thisFreeFree = ffDoneQ.get()
                freeFree += thisFreeFree['intensity']
                if verbose:
                    print('ff Z %i'%(thisFreeFree['Z']))
            for p in ffProcesses:
                if not isinstance(p, str):
                    p.terminate()
            self.FreeFree = {'wavelength':wavelength, 'intensity':freeFree.squeeze()}
        #
            fbProcesses = []
            for i in range(proc):
                p = mp.Process(target=mputil.doFbQ, args=(fbWorkerQ, fbDoneQ))
                p.start()
                fbProcesses.append(p)
    #       timeout is not necessary
            for p in fbProcesses:
                if p.is_alive():
                    p.join(timeout=timeout)
            #
            for ifb in range(fbWorkerQSize):
                thisFreeBound = fbDoneQ.get()
                if 'errorMessage' not in thisFreeBound.keys():
                    freeBound += thisFreeBound['intensity'].squeeze()
                    if verbose:
                        print('fb ion  %s'%(thisFreeBound['ions']))

            for p in fbProcesses:
                if not isinstance(p, str):
                    p.terminate()
        #
        if doLines:
            ionProcesses = []
            for i in range(proc):
                p = mp.Process(target=mputil.doIonQ, args=(ionWorkerQ, ionDoneQ))
                p.start()
                ionProcesses.append(p)
        #       timeout is not necessary
            for p in ionProcesses:
        #            if p.is_alive():
        #                p.join()
                    p.join(timeout=timeout)
            #
            for ijk in range(ionWorkerQSize):
                out = ionDoneQ.get()
                ionS = out[0]
                if verbose:
                    print(' collecting ion calculation for %s'%(ionS))
                thisIon = out[1]
                thisIntensity = thisIon.Intensity
                if 'errorMessage' not in sorted(thisIon.Spectrum.keys()):
                    self.Finished.append(ionS)
                    if keepIons:
                        self.IonInstances[ionS] = copy.deepcopy(thisIon)
                    if setupIntensity:
                        for akey in sorted(self.Intensity.keys()):
                            self.Intensity[akey] = np.hstack((copy.copy(self.Intensity[akey]),
                                thisIntensity[akey]))
                    else:
                        setupIntensity = True
                        self.Intensity  = thisIntensity
                    #
                    lineSpectrum += thisIon.Spectrum['intensity']
                   # check for two-photon emission
                    if len(out) == 3:
                        tp = out[2]
                        twoPhoton += tp['intensity'].squeeze()
                else:
                    if 'errorMessage' in sorted(thisIntensity.keys()):
                        print(thisIntensity['errorMessage'])
                #
            for p in ionProcesses:
                if not isinstance(p, str):
                    p.terminate()
        #
        #
        #
        if doContinuum:
            self.FreeBound = {'wavelength':wavelength, 'intensity':freeBound.squeeze()}
            cont = freeFree.squeeze() + freeBound.squeeze()
            if doLines:
                cont += twoPhoton.squeeze()
            self.Continuum = {'wavelength':wavelength, 'intensity':cont}
        if doLines:
            self.LineSpectrum = {'wavelength':wavelength, 'intensity':lineSpectrum.squeeze()}
            if doContinuum:
                self.TwoPhoton = {'wavelength':wavelength, 'intensity':twoPhoton.squeeze()}

        #
        if doContinuum:
            total += freeFree + freeBound
            if doLines:
                total += twoPhoton
        if doLines:
                total += lineSpectrum
        self.Total = total
        #
        t2 = datetime.now()
        dt = t2 - t1
        print(' elapsed seconds = %12.3f'%(dt.seconds))
        #
        if nTempDens == 1:
            integrated = total
        else:
            integrated = total.sum(axis=0)
        #
        if type(label) == type(''):
            if hasattr(self, 'Spectrum'):
                self.Spectrum[label] = {'wavelength':wavelength, 'intensity':total.squeeze(),
                'filter':filter[0],   'filterWidth':filter[1], 'integrated':integrated,
                'ions':self.IonsCalculated, 'em':em, 'Abundance':self.AbundanceName, 'xlabel':xlabel,
                'ylabel':ylabel, 'minAbund':minAbund}
            else:
                self.Spectrum = {label:{'wavelength':wavelength, 'intensity':total.squeeze(),
                'filter':filter[0],   'filterWidth':filter[1], 'integrated':integrated,
                'ions':self.IonsCalculated, 'em':em, 'Abundance':self.AbundanceName, 'xlabel':xlabel,
                'ylabel':ylabel}, 'minAbund':minAbund}
        else:
            self.Spectrum ={'wavelength':wavelength, 'intensity':total.squeeze(),
            'filter':filter[0], 'filterWidth':filter[1], 'integrated':integrated,
            'ions':self.IonsCalculated, 'em':em, 'Abundance':self.AbundanceName, 'xlabel':xlabel,
            'ylabel':ylabel, 'minAbund':minAbund, 'todo':self.Todo}
