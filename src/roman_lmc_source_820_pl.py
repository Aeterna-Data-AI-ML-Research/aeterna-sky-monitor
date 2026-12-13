"""Compare the Roman source 820 with both published OGLE LMC delta Scuti ridges."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import io

from astropy.io.votable import parse_single_table
import numpy as np
import requests

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det_catalogs import VIZIER_MIRRORS
from roman_lmc_microstamps import atomic_bytes
from roman_lmc_source_820_catalogs import evidence
from roman_lmc_source_820_q import seal_results

OUT = Path('/output')
CALIBRATION = OUT/'calibration'
LEDGER = Path('/shared/progress.sqlite3')
ROMAN = ('F062','F106','F158','F213')
FILTER_URLS = ('https://svo2.cab.inta-csic.es/theory/fps/fps.php',
               'https://svo.cab.inta-csic.es/theory/fps/fps.php')
VIZIER_MAP = 'J/ApJS/252/23/table1'
CALSPEC = 'https://ssb.stsci.edu/cdbs/calspec/'
SPECTRA = dict(A0V='hd116405_stis_008.fits', A5V='hd14943_stis_006.fits',
               A6V='hd163466_stis_007.fits', F4V='hd031128_stis_007.fits',
               F7V='hd111980_stis_007.fits')


def download(urls, params, accept, path):
    errors = []
    for url in urls:
        try:
            with requests.get(url, params=params, timeout=(12,35)) as response:
                response.raise_for_status()
                payload = response.content
                metadata = accept(payload)
                atomic_bytes(path,payload)
                return dict(url=response.url,bytes=len(payload),sha256=sha(path,retries=5),**metadata)
        except (ValueError, OSError, requests.RequestException) as error:
            errors.append(f'{url}: {str(error)[:220]}')
    raise ValueError('Calibration receipt unavailable: '+'; '.join(errors))


def parse_profile(payload):
    table = parse_single_table(io.BytesIO(payload))
    curve = table.to_table()
    wavelength = np.asarray(curve['Wavelength'].quantity.to_value('Angstrom'),dtype=float)
    response = np.asarray(curve['Transmission'],dtype=float)
    valid = np.isfinite(wavelength)&np.isfinite(response)
    params = {item.name:item.value for item in table.params}
    pivot = np.trapezoid(response[valid]*wavelength[valid],wavelength[valid])/np.trapezoid(
        response[valid]/wavelength[valid],wavelength[valid])
    return wavelength[valid],response[valid],dict(filter_id=str(params['filterID']),
                zero_point_jy=float(params['ZeroPoint']),detector_type=int(params['DetectorType']),
                pivot_angstrom=float(np.sqrt(pivot)))


def filter_info(payload):
    wavelength,response,meta = parse_profile(payload)
    if len(wavelength)<5 or not np.all(np.diff(wavelength)>0) or (response<0).any():
        raise ValueError('Invalid filter transmission curve')
    return meta


def map_info(payload):
    body = payload.decode()
    if '#Name: '+VIZIER_MAP not in body or 'OVERFLOW' in body or '#Error' in body:
        raise ValueError('Reddening query did not return a complete map cone')
    return dict(table=VIZIER_MAP)


def spectrum_info(payload):
    if not payload.startswith(b'SIMPLE  ='):
        raise ValueError('Invalid CALSPEC FITS file')
    return {}


def calibration(record):
    source,_,_,hashes = evidence()
    CALIBRATION.mkdir(exist_ok=True)
    filters = {k:f'Roman/WFI.{k}' for k in ROMAN}
    filters.update(V='Generic/Bessell.V', I='Generic/Bessell.I', OGLE_V='LCO/OGLE-IV.V', OGLE_I='LCO/OGLE-IV.I')
    services = [(name,FILTER_URLS,{'ID':ident},filter_info,f'{name}.xml') for name,ident in filters.items()]
    services += [(name,(CALSPEC+filename,),None,spectrum_info,filename) for name,filename in SPECTRA.items()]
    services.append(('reddening',VIZIER_MIRRORS,
                     {'-source':VIZIER_MAP,'-c':f'{source["ra_deg"]:.9f} {source["dec_deg"]:.9f}',
                      '-c.rm':'8','-out.add':'_RAJ2000,_DEJ2000,_r','-out':'**','-out.max':'1500'},
                      map_info,'reddening.tsv'))

    def acquire(item):
        name,urls,params,accept,filename = item
        try:
            return name,dict(status='verified',path=filename,**download(urls,params,accept,CALIBRATION/filename))
        except ValueError as error:
            return name,dict(status='unavailable',error=str(error))

    results = {}
    with ThreadPoolExecutor(max_workers=5) as pool:
        for name,result in pool.map(acquire,services):
            results[name] = result
            record('source_820_pl_calibration_asset','succeeded',asset=name,availability=result['status'],
                   sha256=result.get('sha256'),error=result.get('error'))
    required = (*ROMAN,'V','I','reddening')
    if any(results[k]['status']!='verified' for k in required):
        raise ValueError(f'Missing required calibration receipts for {[k for k in required if results[k]["status"]!="verified"]}')
    path = OUT/'calibration_receipts.json'
    write_json(path,dict(source=source,evidence=hashes,assets=results))
    record('source_820_pl_calibration_sealed','succeeded',sha256=sha(path,retries=5))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('calibration','assess'))
    stage = parser.parse_args().stage
    with (progress_run(LEDGER,f'roman_lmc_source_820_pl_{stage}') as record,
          resource_log(OUT/f'{stage}_resources.csv',working_set_guard=True) as resources):
        try:
            if stage=='calibration':
                calibration(record)
            else:
                from roman_lmc_source_820_pl_science import assess
                assess(record)
        finally:
            record('resource_monitor','succeeded',**resources)
    if stage=='assess':
        seal_results()


if __name__=='__main__':
    main()
