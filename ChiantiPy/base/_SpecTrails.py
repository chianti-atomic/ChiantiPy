"""
Base class used in several ChiantiPy objects
"""

from datetime import datetime
import pickle

import numpy as np
import matplotlib.pyplot as plt

import ChiantiPy.tools.util as util
import ChiantiPy.tools.io as chio
import ChiantiPy.tools.data as chdata
import ChiantiPy.tools.constants as const


class specTrails(object):
    """
    a collection of methods for use in spectrum calculations
    """


    def ionGate(self, elementList = None, ionList = None, minAbund=None, doLines=1, doContinuum=1,
        doWvlTest=1, doIoneqTest=1, includeDiel=False,  verbose=False):
        '''
        creates a list of ions for free-free, free-bound, and line intensity calculations
        if doing the radiative losses, accept all wavelength -> doWvlTest=0
        the list is a dictionary self.Todo
        '''
        #
        masterlist = chdata.MasterList
        abundAll = self.AbundAll
        #
        nonzed = abundAll > 0.
        minAbundAll = abundAll[nonzed].min()
        if minAbund:
            if minAbund < minAbundAll:
                minAbund = float(minAbundAll)
        ionInfo = chio.masterListInfo()
        #
        if doWvlTest:
            if hasattr(self, 'Wavelength'):
                wvlRange = [self.Wavelength.min(), self.Wavelength.max()]
            elif hasattr(self, 'WvlRange'):
                wvlRange = self.WvlRange
            else:
                print(' need a wavelength range in ionGate ')
        #
        temperature = self.Temperature
        if temperature is not None:
            out = util.attr_check('Temperature',  temperature)
            setattr(self, out['name'],  out['new_value'])
            if out['new_value'] is None:
                raise ValueError(' temperature can not be None')
            self.Ntemp = out['nvalue']
        else:
            raise ValueError('temperature not defined')
        #
        #
        todo = {}
        zTodo = []
        #
        if elementList:
            elementListLower = []
            for i,  element in enumerate(elementList):
                elementListLower.append(element.lower())
        #
        if elementList:
            if verbose:
                print(' \n in elementList \n')
            for i,  element in enumerate(elementListLower):
                if verbose:
                    print('el = %s'%(element))
                z = util.el2z(element)
                zTodo.append(z)
                for stage in range(1, z+1):
                    ion = util.zion2name(z,  stage)
                    if ion in masterlist:
                        nameDict = util.convertName(ion)
                        if doLines:
                                todo[ion] = 'line'
                        if doContinuum and not nameDict['Dielectronic']:
                            # bare ions will be added later
                            if stage != 1:
                                if ion not in todo.keys():
                                    todo[ion] = 'ff'
                                else:
                                    todo[ion] += '_ff_fb'
                        if verbose:
                            print(' %s  %s '%(ion,  todo[ion]))
                        # add bare nuclei
                if doContinuum:
                    zSet = set(zTodo)
                    for z in zSet:
                        gname = util.zion2name(z, z+1)
                        todo[gname] = 'ff_fb'

        if verbose:
            print(' \n after elementList \n')
            for anion in todo.keys():
                print(' %s  %s'%(anion,  todo[anion]))

        if ionList:
            if verbose:
                print(' \n in ionList \n')
            for one in ionList:
                nameDict = util.convertName(one)
                zTodo.append(nameDict['Z'])
                if masterlist.count(one):
                    if doLines:
                        todo[one] = 'line'
                    if verbose:
                        print(' %s in the CHIANTI database'%(one))
                else:
                    if verbose:
                        pstring = ' %s not in CHIANTI database'%(one)
                        print(pstring)
                if doContinuum and not nameDict['Dielectronic'] and nameDict['Ion'] < 31:
                    if one not in todo.keys():
                        todo[one] = 'ff_fb'
                    else:
                        todo[one] += '_ff_fb'

#        # add bare nuclei
#        if doContinuum:
#            zSet = set(zTodo)
#            for z in zSet:
#                gname = util.zion2name(z, z+1)
#                todo[gname] = 'ff_fb'


        if verbose:
            print(' \n after ionList \n')
            for anion in todo.keys():
                print(' %s  %s'%(anion,  todo[anion]))


        if doIoneqTest:
            if verbose:
                print(' \n in ioneq test \n')
            toPop = []
            for ionS in todo.keys():
#                ioneqTest = (temperature.max() >= ionInfo[ionS]['tmin']) and (temperature.min() <= ionInfo[ionS]['tmax'])
                try:
                    ioneqTest = (temperature.max() >= ionInfo[ionS]['tmin']) and (temperature.min() <= ionInfo[ionS]['tmax'])
                except:
                    ioneqTest = (temperature >= ionInfo[ionS]['tmin']) or (temperature <= ionInfo[ionS]['tmax'])
                if not ioneqTest:
                    toPop.append(ionS)
                else:
                    if verbose:
                        print('passes ioneqtest  %s'%( ionS))
            for badion in toPop:
                if verbose:
                    print('fails ioneqtest %s'%(badion))
                todo.pop(badion)

        if verbose:
            print(' \n after ioneq test \n')
            for anion in todo.keys():
                print(' %s  %s'%(anion,  todo[anion]))

        if doWvlTest:
            if verbose:
                print(' \n doing wvltest \n')
            toPop = []
            for ionS in todo:
                # bare ions have wmin=0 and wmax=1.e+30

                if self.Defaults['wavelength'] == 'angstrom':
                    wmin = ionInfo[ionS]['wmin']
                    wmax = ionInfo[ionS]['wmax']
                elif self.Defaults['wavelength'] == 'nm':
                    wmin = ionInfo[ionS]['wmin']/10.
                    wmax = ionInfo[ionS]['wmax']/10.
                elif self.Defaults['wavelength'] == 'ev':
                    wmin = const.ev2Ang/ionInfo[ionS]['wmax']
                    wmax = const.ev2Ang/ionInfo[ionS]['wmin']
                elif self.Defaults['wavelength'] == 'kev':
                    wmin = const.kev2Ang/ionInfo[ionS]['wmax']
                    wmax = const.kev2Ang/ionInfo[ionS]['wmin']

                if verbose:
                    print('%s wmin:  %10.2e  wmax:  %10.2e'%(ionS,  wmin,  wmax))

                if doWvlTest:
                    wvlTestMin = wvlRange[0] <= wmax
                    wvlTestMax = wvlRange[1] >= wmin
                else:
                    wvlTestMin = 1
                    wvlTestMax = 1
                if verbose:
                    print(' %s  %8.2f  %8.2f %8.2f %8.2f'%(ionS, ionInfo[ionS]['wmin'], ionInfo[ionS]['wmax'], wvlRange[0], wvlRange[1]))
                    print(' %s wvlTestMin  %s  wvlTestMax %s'%(ionS, wvlTestMin, wvlTestMax))
                if wvlTestMin and wvlTestMax:
                    if verbose:
                        print(' %s passed wvl test'%(ionS))
                else:
                    toPop.append(ionS)
            for badion in toPop:
                if verbose:
                    print('fails wvltest %s'%(badion))
            for badion in toPop:
                todo[badion] = todo[badion].replace('line', '')

        if verbose:
            print(' \n after wvl test \n')
            for anion in todo.keys():
                print(' %s  %s'%(anion,  todo[anion]))
        #
        #
        #  the relative H abundance is 1.0, the rest are all smaller
        if minAbund is not None and type(minAbund) is float:
            if verbose:
                print(' \n doing minAbund test \n')
            for iz in range(1, 31):
#                abundance = chdata.Abundance[self.AbundanceName]['abundance'][iz-1]
                abundance = self.Abundance[iz-1]
                if abundance >= minAbund:
                    if verbose:
                        print(' %5i %5s abundance = %10.2e '%(iz, const.El[iz-1],  abundance))
                    #
                    for ionstage in range(1, iz+1):
                        ionS = util.zion2name(iz, ionstage)
                        masterListTest = ionS in masterlist
                        masterListInfoTest = ionS in sorted(ionInfo.keys())
                        if masterListTest or masterListInfoTest:
                            if masterListTest or masterListInfoTest:
                                if doWvlTest:
                                    wvlTestMin = wvlRange[0] <= ionInfo[ionS]['wmax']
                                    wvlTestMax = wvlRange[1] >= ionInfo[ionS]['wmin']
                                else:
                                    wvlTestMin = 1
                                    wvlTestMax = 1
                            if self.Ntemp == 1:
                                ioneqTest = (temperature >= ionInfo[ionS]['tmin']) and \
                                    (temperature <= ionInfo[ionS]['tmax'])
                            else:
                                ioneqTest = (temperature.max() >= ionInfo[ionS]['tmin']) and \
                                    (temperature.min() <= ionInfo[ionS]['tmax'])
                        # construct similar test for the dielectronic files
                        ionSd = util.zion2name(iz, ionstage, dielectronic=1)
                        masterListTestD = ionSd in masterlist
                        masterListInfoTestD = ionSd in sorted(ionInfo.keys())
                        if masterListTestD or masterListInfoTestD:
                            if doWvlTest:
                                wvlTestMinD = wvlRange[0] <= ionInfo[ionSd]['wmax']
                                wvlTestMaxD = wvlRange[1] >= ionInfo[ionSd]['wmin']
                            else:
                                wvlTestMinD = 1
                                wvlTestMaxD = 1
                            if self.Ntemp > 1:
                                ioneqTestD = (temperature.max() >= ionInfo[ionSd]['tmin']) and (temperature.min() <=ionInfo[ionSd]['tmax'])
                            else:
                                ioneqTestD = (temperature >= ionInfo[ionSd]['tmin']) and (temperature <=ionInfo[ionSd]['tmax'])
                            #
                        if masterListTest and wvlTestMin and wvlTestMax and ioneqTest and doLines:
                            if verbose:
                                print(' %s passed mList, wvlTest, ioneqTest'%(ionS))
                            if ionS in sorted(todo.keys()):
                                todo[ionS] += '_line'
                            else:
                                todo[ionS] = 'line'
                        # get dielectronic lines
                            if verbose:
                                print(' for ion %s do : %s'%(ionS, todo[ionS]))
                        if masterListTestD and wvlTestMinD and wvlTestMaxD and ioneqTestD and doLines:
                            if ionSd in sorted(todo.keys()):
                                todo[ionSd] += '_line'
                            else:
                                todo[ionSd] = 'line'
                            if verbose:
                                print(' for ion %s do : %s'%(ionSd, todo[ionSd]))
        #
                    #
                    for ionstage in range(2, iz+2):
                        ionS = util.zion2name(iz, ionstage)
                        if ionS in ionInfo.keys():
                            if self.Ntemp > 1:
                                ioneqTest = (temperature.max() >= ionInfo[ionS]['tmin']) and (temperature.min() <= ionInfo[ionS]['tmax'])
                            else:
                                ioneqTest = (temperature >= ionInfo[ionS]['tmin']) and (temperature <= ionInfo[ionS]['tmax'])
                        else:
                            ioneqTest = 1
                        # construct similar test for the dielectronic files
                        if ioneqTest and doContinuum:
                            # ionS is the target ion, cannot be the neutral for the continuum
#                            if verbose:
#                                print(' setting up continuum calculation for %s  '%(ionS))
                            if ionstage == iz+1 and doContinuum:
                                # this is the bare ion
                                if ionS in sorted(todo.keys()):
                                    todo[ionS] += '_ff_fb'
                                else:
                                    todo[ionS] = 'ff_fb'
                                if verbose:
                                    print(' for ion %s do : %s'%(ionS, todo[ionS]))
                            elif doContinuum:
                                if ionS in sorted(todo.keys()):
                                    todo[ionS] += '_ff_fb'
                                else:
                                    todo[ionS] = 'ff_fb'
                                if verbose:
                                    print(' for ion %s do : %s'%(ionS, todo[ionS]))
        if verbose:
            print(' finished minabund test \n')

        if verbose:
            print(' \n after minabund test \n')
            for anion in todo.keys():
                print(' %s  %s'%(anion,  todo[anion]))

        #  remove dupicates
#        todoSet = set(todo)
#        self.Todo = list(todoSet)
        dielList = []
        if not includeDiel:
            for akey in todo:
                if 'd' in akey[-1]:
                    dielList.append(akey)
                    if verbose:
                        print(' added dielectronic ion to diellist%s'%(akey))
        newTodo = {}
        for akey in todo:
            if akey not in dielList:
                newTodo[akey] = todo[akey]
        self.Todo = newTodo
        if len(self.Todo.keys()) == 0:
            print(' no elements have been selected')
            print(' it is necessary to provide an elementList, an ionList, or set minAbund > 0.')
        return
    #
    # -------------------------------------------------------------------------
    #
    def restoreData(self,  filename):
        """

        :param filename: filename where the pickle file of the saved data to be loaded
        :type filename: str

        """
        with open(filename, 'rb') as inpt:
            data = pickle.load(inpt)

        for akey in data.keys():
            setattr(self, akey,  data[akey])
        return

    #
    # -------------------------------------------------------------------------
    #
    def saveData(self, filename, verbose=False):
        """

        :param filename: filename where the pickle file of the saved data will be stored
        :type filename: str

        following running a multi-ion calculation (bunch, spectrum, mspectrum, ipymspectrum, radloss,
        save the calculation as a dictionary to a pickle file
        """

        t0 = datetime.now()
        data = {'Filename':filename, 'Date':t0.strftime('%Y %B %d %H%M'),
            'ClassName':self.__class__.__name__}
        for aname in self.__dict__.keys():
            if hasattr(self, aname):
                data[aname] = getattr(self, aname)

        with open(filename, 'wb') as outpt:
            pickle.dump(data, outpt)

        if verbose:
            for aname  in data:
                print(' saving attribute:  %s'%(aname))



    def spectrumPlot(self,  wvlRange=None, index=None, integrated=False, saveFile=False,
        doLabel=True, doTitle=True, top=10, plotAll=True):
        '''
        to plot the spectrum as a function of wavelength

        Keyword Arguments
        -----------------

        wvlRange:  2 element tuple, list or array determines the wavelength range to plot

        index:  `int`
            selects the temperature of the calculated spectrum

        integrated:  `bool`
            if True, plots the integrated/summed spectrum

        saveFile:  `bool`, `str`
            if set, saves the plot to 'saveFile'

        doLabel: `bool`
            if set to True, labels of the top spectral lines are added

        doTitle:  `bool` if True, then a title is applied to the plot (default=True)


        top:  integer
            specifies to plot only the top strongest lines, default = 10
            if set to None, all lines are plotted

        '''
        if hasattr(self, 'Spectroscopic'):
            title1 = self.Spectroscopic
        elif hasattr(self, 'ClassName'):
            title1 = self.ClassName
        else:
            title1 = self.__class__.__name__

        if wvlRange is None:
            if hasattr(self, 'WvlRange'):
                wvlRange = self.WvlRange
            else:
                wvlRange = [self.Spectrum['wavelength'].min(),  self.Intensity['wavelength'].max()]
#                print(' wvlRange should be specified')


        nTempDens = self.NTempDens

        if hasattr(self, 'LineSpectrum'):
            doLines = True
        else:
            doLines = False

        if hasattr(self, 'Continuum'):
            doContinuum = True
        else:
            doContinuum = False


        if integrated:
            if doLines:
                lineIntensity = self.Intensity['integrated']
                lineWvl = self.Intensity['wvl']
                lineIonS = self.Intensity['ionS']
                wvlIndex = util.between(lineWvl, wvlRange)
            if doContinuum:
                if self.Ntemp > 1:
                    continuum = self.Continuum['intensity'].sum(axis=0)
                    freeFree = self.FreeFree['intensity'].sum(axis=0)
                    freeBound = self.FreeBound['intensity'].sum(axis=0)
                else:
                    continuum = self.Continuum['intensity']
                    freeFree = self.FreeFree['intensity']
                    freeBound = self.FreeBound['intensity']

        elif nTempDens == 1:
            index = 0
            if doLines:
                lineIntensity = self.Intensity['intensity']
                lineWvl = self.Intensity['wvl']
                lineIonS = self.Intensity['ionS']
            if doContinuum:
                continuum = self.Continuum['intensity']
                freeFree = self.FreeFree['intensity']
                freeBound = self.FreeBound['intensity']
        else:
            if index is None:
                index = nTempDens//2
            if doLines:
                lineIntensity = self.Intensity['intensity'][index]
                lineWvl = self.Intensity['wvl']
                lineIonS = self.Intensity['ionS']
            if doContinuum:
                continuum = self.Continuum['intensity'][index]
                freeFree = self.FreeFree['intensity'][index]
                freeBound = self.FreeBound['intensity'][index]
        if doLines:
            wvlIndex = util.between(lineWvl, wvlRange)

        if doLines:
            lineIntensity = lineIntensity[wvlIndex]
            lineWvl = lineWvl[wvlIndex]
            lineIonS = lineIonS[wvlIndex]

            lineIonSpectr = []
            for anion in lineIonS:
                nameDict = util.convertName(anion)
                lineIonSpectr.append(nameDict['spectroscopic'])
            lineIonSpectr = np.asarray(lineIonSpectr)

        if doLines:
            self.Error = 0
            if lineWvl.size == 0:
                print('No lines in this wavelength interval')
                self.Error = 1
                self.Message = 'No lines in this wavelength interval'
                return
            elif top is None:
                top = 0
                lineWvl = []
            elif lineWvl.size > top:
                intsrt = np.argsort(lineIntensity)
                lineWvl = lineWvl[intsrt[-top:]]
                lineIonS = lineIonS[intsrt[-top:]]
                lineIonSpectr = lineIonSpectr[intsrt[-top:]]
                lineIntensity = lineIntensity[intsrt[-top:]]
            else:
                top = lineWvl.size

        fig,  ax = plt.subplots(tight_layout = True,  figsize = [7.4, 5.5])
        ax.set_xlabel(self.Spectrum['xlabel'])
        ax.set_ylabel(self.Spectrum['ylabel'])


        #
        #
        if integrated:
            spectrum = self.Spectrum['integrated']
            if 'wavelength' in sorted(self.Spectrum.keys()):
#                plt.plot(self.Spectrum['wavelength'], spectrum)
                ax.plot(self.Spectrum['wavelength'], spectrum)
                if plotAll:
                    if doContinuum:
                        ax.plot(self.Spectrum['wavelength'], freeFree)
                        ax.plot(self.Spectrum['wavelength'], freeBound)
                        ax.plot(self.Spectrum['wavelength'], continuum)
            elif 'wvl' in sorted(self.Spectrum.keys()):
                ax.plot(self.Spectrum['wvl'], self.Spectrum['integrated'])
                if plotAll:
                    if doContinuum:
                        ax.plot(self.Spectrum['wvl'], freeFree)
                        ax.plot(self.Spectrum['wvl'], freeBound)
            title = title1 + ' integrated spectrum'
        else:
            nTempDens = self.NTempDens
            if nTempDens == 1:
            #
                spectrum = self.Spectrum['intensity']
                if 'wavelength' in sorted(self.Spectrum.keys()):
                    ax.plot(self.Spectrum['wavelength'], spectrum)
                    if plotAll:
                        if doContinuum:
                            ax.plot(self.Spectrum['wavelength'], freeFree)
                            ax.plot(self.Spectrum['wavelength'], freeBound)
                    if doContinuum:
                        ax.plot(self.Spectrum['wavelength'], continuum)
                elif 'wvl' in sorted(self.Spectrum.keys()):
                    ax.plot(self.Spectrum['wvl'], spectrum)
                    if plotAll:
                        ax.plot(self.Spectrum['wvl'], freeFree)
                        ax.plot(self.Spectrum['wvl'], freeBound)
                title = title1 + ' Temperature = %10.2e K'%(self.Temperature)
            else:
                if index is None:
                    index = nTempDens/2
                spectrum = self.Spectrum['intensity'][index]
                if 'wavelength' in sorted(self.Spectrum.keys()):
                    ax.plot(self.Spectrum['wavelength'], spectrum)
                    if plotAll:
                        if doContinuum:
                            ax.plot(self.Spectrum['wavelength'], freeFree)
                            ax.plot(self.Spectrum['wavelength'], freeBound)
                            ax.plot(self.Spectrum['wavelength'], continuum)
                elif 'wvl' in sorted(self.Spectrum.keys()):
                    ax.plot(self.Spectrum['wvl'], spectrum)
                    if plotAll:
                        if doContinuum:
                            ax.plot(self.Spectrum['wvl'], freeFree)
                            ax.plot(self.Spectrum['wvl'], freeBound)
                title = title1 + ' Temperature = %10.2e K for index = %3i'%(self.Temperature[index],  index)

        if doTitle:
            ax.set_title(title)
        else:
            print(title)


        if doLines and doLabel:
            useFilter = self.Spectrum['filter']
            useFactor = self.Spectrum['filterWidth']
            for iwvl, awvl in enumerate(lineWvl):
                filterFactor = useFilter(self.Spectrum['wavelength'], awvl, factor=useFactor).max()
                # need to take into account the continuum
                idx = np.argmin(np.abs(lineWvl[iwvl] - self.Wavelength))
                spIntens = filterFactor*lineIntensity[iwvl]
                if doContinuum:
                    spIntens += continuum[idx]
                ax.plot([awvl,  awvl], [0.,  1.2*spIntens], 'k')
                ypos = 1.25*spIntens
                lbl = lineIonSpectr[iwvl] + ' %8.3f'%(awvl)
                ax.text(awvl,  ypos, lbl, va='bottom', ha='center',rotation='vertical')

        wdx = util.between(self.Spectrum['wavelength'],  wvlRange)
        if len(spectrum.shape) == 1:
            ymax = spectrum[wdx].max()
        else:
            ymax = spectrum[:, wdx].max()
        if doLines and doLabel:
            ax.set_xlim(left = wvlRange[0],  right = wvlRange[1])
            ax.set_ylim(bottom = 0., top = 1.8*ymax)
        else:
            ax.set_xlim(left = wvlRange[0],  right = wvlRange[1])
            ax.set_ylim(bottom = 0., top = 1.1*ymax)

        if saveFile:
            ax.savefig(saveFile)
        self.PlotObj = {'fig':fig,  'ax':ax}
