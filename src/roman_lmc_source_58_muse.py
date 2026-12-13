"""Register and extract the shallow archival MUSE spectrum on native cube pixels."""
import csv

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import mad_std
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.optimize import least_squares

from roman_dense_cutouts import sha


BETA = 2.8
C_KMS = 299792.458
WIDE_WINDOWS = ((5600., 6000.), (6100., 6500.), (6650., 6950.), (7100., 7450.), (8050., 8300.))
FEATURE_WINDOWS = {'Mg_b': (5150., 5200.), 'H_alpha': (6550., 6580.),
                   'Ca_II_triplet': (8470., 8710.)}


def gaussian_moffat(cx, cy, xx, yy, fwhm):
    scale = fwhm/(2*np.sqrt(2**(1/BETA)-1))
    rr = (xx-cx)**2+(yy-cy)**2
    return (BETA-1)/(np.pi*scale*scale)*(1+rr/scale**2)**-BETA


def gaia_position(row, epoch):
    center = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
    if row.get('pmra') and row.get('pmdec'):
        dt = epoch-float(row['ref_epoch'])
        shift = np.array([float(row['pmra']), float(row['pmdec'])])*dt*u.mas
        center = center.spherical_offsets_by(*shift)
    return center


def fit_star(image, x, y, noise):
    yy, xx = np.indices(image.shape)
    near = np.isfinite(image) & (np.hypot(xx-x, yy-y) <= 6)
    if near.sum()<25:
        return None
    X, Y, z = xx[near], yy[near], image[near]
    bg = float(np.median(z))
    peak = float(np.max(z)-bg)
    if peak<7*noise:
        return None
    def residual(p):
        model = p[0]*gaussian_moffat(p[1],p[2],X,Y,p[3])+p[4]+p[5]*(X-x)+p[6]*(Y-y)
        return (model-z)/noise
    guess = [max(10*peak, 10.),x,y,4.,bg,0.,0.]
    low = [0.,x-4.,y-4.,1.6,-np.inf,-np.inf,-np.inf]
    high = [np.inf,x+4.,y+4.,8.,np.inf,np.inf,np.inf]
    f = least_squares(residual,guess,bounds=(low,high),loss='soft_l1',f_scale=2.,max_nfev=180)
    a, cx, cy, width, *_ = f.x
    if not f.success or a*gaussian_moffat(cx,cy,cx,cy,width)<7*noise or not 1.7<width<7.9:
        return None
    return dict(x=float(cx),y=float(cy),fwhm=float(width),white_fit_flux=float(a),
                offset=[float(cx-x),float(cy-y)], rms=float(np.sqrt(np.mean(f.fun**2))))


def registration(reference, sky_wcs, gaia, epoch):
    from scipy.spatial import cKDTree

    valid=np.isfinite(reference)
    sky=np.nanmedian(reference)
    filled=np.where(valid,reference,sky)
    contrast=gaussian_filter(filled,1.)-gaussian_filter(filled,5.)
    noise=float(mad_std(contrast[valid]))
    y,x=np.indices(reference.shape)
    peaks=valid & (contrast==maximum_filter(contrast,size=7)) & (contrast>5*noise)
    peaks &= (x>7)&(y>7)&(x<reference.shape[1]-8)&(y<reference.shape[0]-8)
    peaks_xy=np.column_stack((x[peaks],y[peaks]))
    order=np.argsort(-contrast[peaks])[:140]
    fits_list=[]
    for source in peaks_xy[order]:
        fit=fit_star(reference,*source,max(noise,1e-6))
        if fit and np.linalg.norm(fit['offset'])<2:
            fits_list.append(fit)
    actual=np.array([(row['x'],row['y']) for row in fits_list])
    if len(actual)<6:
        raise ValueError(f'Only {len(actual)} usable MUSE white-light centroids')
    expected=[]
    ids=[]
    for source in gaia:
        if float(source['phot_g_mean_mag'])>20.4:
            continue
        px,py=sky_wcs.world_to_pixel(gaia_position(source,epoch))
        if 6<px<reference.shape[1]-7 and 6<py<reference.shape[0]-7:
            expected.append((float(px),float(py)))
            ids.append(source['source_id'])
    expected=np.array(expected)
    tree=cKDTree(actual)
    indices=tree.query_ball_point(expected,10.)
    offsets=[actual[k]-expected[i] for i,idx in enumerate(indices) for k in idx]
    if not offsets:
        raise ValueError('No plausible Gaia translation for the MUSE white-light image')
    def assignment(shift, radius):
        distance, which=tree.query(expected+shift)
        ok=distance<radius
        once=np.bincount(which[ok],minlength=len(actual))
        ok &= once[which]==1
        return distance, which, ok
    def quality(shift):
        distance,_,ok=assignment(shift,1.35)
        return int(ok.sum()), -float(np.sum(distance[ok]**2))
    translation=max(offsets,key=quality)
    _,which,ok=assignment(translation,1.35)
    translation=np.median(actual[which[ok]]-expected[ok],axis=0)
    distance,which,ok=assignment(translation,1.35)
    if ok.sum()<5:
        raise ValueError(f'Only {ok.sum()} coherent Gaia matches for the MUSE white-light image')
    anchors=[dict(fits_list[which[i]],reference=str(ids[i]),predicted_xy=expected[i].tolist(),
                  residual_px=float(distance[i]),used=True) for i in np.flatnonzero(ok)]
    width=float(np.median([r['fwhm'] for r in anchors]))
    return anchors,translation,width,float(np.sqrt(np.mean(distance[ok]**2))),fits_list


def extract(data, var, wave, area_x, area_y, target, companions, width):
    shape = (len(wave),4)
    results = np.full(shape,np.nan)
    px,py = np.indices(data.shape[1:])
    use = (np.hypot(py-target[0],px-target[1])<20)
    ix,iy = area_x[use],area_y[use]
    spatial = np.column_stack((np.ones(len(ix)),(ix-target[0])/10,(iy-target[1])/10))
    centers = [target,*companions[np.linalg.norm(companions-target,axis=1)<24]]
    for idx, lam in enumerate(wave):
        y,s = data[idx][use],var[idx][use]
        ok = np.isfinite(y)&np.isfinite(s)&(s>0)
        if ok.sum()<35:
            continue
        profile_width = width*(lam/6200.)**-.20
        model = np.column_stack([gaussian_moffat(cx,cy,ix,iy,profile_width)
                                 for cx,cy in centers]+[spatial])
        iw = 1/np.sqrt(s[ok])
        a = model[ok]*iw[:,None]
        b = y[ok]*iw
        gram = a.T@a
        if np.linalg.cond(gram)>2e8:
            continue
        cov = np.linalg.inv(gram)
        fit = cov@(a.T@b)
        residual = b-a@fit
        scale = max(1.,float(mad_std(residual)))
        results[idx]=[fit[0],np.sqrt(cov[0,0])*scale, scale, fit[len(centers)]]
    return results


def band_result(wave, estimates, lo, hi):
    a = estimates[(wave>=lo)&(wave<=hi)]
    flux, error = a[:,0], a[:,1]
    use = np.isfinite(flux) & np.isfinite(error) & (error>0)
    flux,error=flux[use],error[use]
    if len(flux)<12:
        return None
    weights = error**-2
    mean = np.average(flux,weights=weights)
    # Robust floor derived from disjoint chunks of 10 wavelength pixels.
    chunks = [float(np.average(x,weights=y)) for x,y in
              zip(np.array_split(flux,max(2,len(flux)//10)),np.array_split(weights,max(2,len(flux)//10)),strict=True)]
    formal = np.sqrt(1/weights.sum())
    empirical = max(formal, mad_std(chunks)/np.sqrt(len(chunks)))
    typical = float(np.median(error))
    pivot = (lo+hi)/2
    # The input FITS flux unit is 10^-20 erg s^-1 cm^-2 A^-1.
    factor = 1e-20*pivot*pivot/2.99792458e18*1e29
    m = -2.5*np.log10(mean*factor/3631e6) if mean>0 else None
    return dict(interval_angstrom=[lo,hi],flux_density_units=float(mean),
                formal_band_error_units=float(formal),chunk_inflated_error_units=float(empirical),
                band_snr=float(mean/empirical),median_per_wavelength_sample_snr=float(mean/typical),
                continuum_ab_mag=float(m) if m is not None else None,
                flux_microjy=float(mean*factor), flux_error_microjy=float(empirical*factor),
                pixels=len(flux))


def local_extract(data, var, wave, target, fwhm, method):
    """Fit within 1.6 arcsec, where the background is less sensitive to remote wings."""
    yy,xx=np.indices(data.shape[1:])
    dx,dy=xx-target[0],yy-target[1]
    r=np.hypot(dx,dy)
    local=r<=8.
    xx,yy,dx,dy,r=[item[local] for item in (xx,yy,dx,dy,r)]
    basis=np.column_stack((np.ones(len(r)),dx/5,dy/5,dx*dx/25,dx*dy/25,dy*dy/25))
    block=data[:,local]
    variance=var[:,local]
    product=np.full((len(wave),2),np.nan)
    for i,lam in enumerate(wave):
        y=block[i]
        err=np.sqrt(np.where(variance[i]>0,variance[i],np.nan))
        valid=np.isfinite(err)&np.isfinite(y)
        profile=gaussian_moffat(*target,xx,yy,fwhm*(lam/6200.)**-.2)
        if method=='quadratic_psf':
            design=np.c_[profile,basis][valid]/err[valid,None]
            if len(design)<30:
                continue
            inverse=np.linalg.pinv(design)
            b=y[valid]/err[valid]
            fit=inverse@b
            floor=max(1.,float(mad_std(b-design@fit)))
            product[i]=[fit[0],np.linalg.norm(inverse[0])*floor]
        else:
            radius=3. if method=='aperture_0p6' else 4.
            source=(r<=radius)&valid
            sky=(r>=4.5)&valid
            if source.sum()<12 or sky.sum()<32:
                continue
            design=basis[sky,:3]/err[sky,None]
            local_sky=np.linalg.pinv(design)/err[sky]
            weight=-(basis[source,:3].sum(axis=0)@local_sky)
            response=profile[source].sum()+weight@profile[sky]
            if response<=.13:
                continue
            product[i]=[(y[source].sum()+weight@y[sky])/response,
                        np.hypot(np.linalg.norm(err[source]),np.linalg.norm(weight*err[sky]))/response]
    return product


def continuum_controls(data,var,wave,target,peers,fwhm):
    selected=(wave>=6100)&(wave<=6500)
    flux=np.asarray(data[selected],dtype=float)
    variance=np.asarray(var[selected],dtype=float)
    valid=np.isfinite(flux)&np.isfinite(variance)&(variance>0)
    weight=np.divide(1.,variance,out=np.zeros_like(variance),where=valid)
    denom=weight.sum(axis=0)
    plane=np.divide(np.sum(np.where(valid,flux,0.)*weight,axis=0),denom,
                    out=np.full(denom.shape,np.nan),where=denom>0)
    stat=np.divide(1.,denom,out=np.full(denom.shape,np.nan),where=denom>0)
    positions=target+12.5*np.column_stack((np.cos(np.arange(12)*np.pi/6), np.sin(np.arange(12)*np.pi/6)))
    legitimate=[xy for xy in positions if np.all(xy>=8.) and np.all(xy<np.array(plane.shape[::-1])-8.)
                and np.all(np.linalg.norm(peers-xy,axis=1)>6.)]
    samples=[]
    for xy in legitimate:
        arr=local_extract(plane[None],stat[None],np.array([6300.]),xy,fwhm,'quadratic_psf')[0]
        if np.isfinite(arr).all():
            samples.append(dict(x=float(xy[0]),y=float(xy[1]),flux_density_units=float(arr[0]),
                                formal_error_units=float(arr[1])))
    target_fit=local_extract(plane[None],stat[None],np.array([6300.]),target,fwhm,'quadratic_psf')[0]
    if len(samples)<3 or not np.isfinite(target_fit).all():
        raise ValueError('Too few neighboring apertures to measure the MUSE background sensitivity')
    distribution=np.array([r['flux_density_units'] for r in samples])
    conversion=1e-20*6300.**2/2.99792458e18*1e29
    return dict(nearby_positions=samples, target_flux_microjy=float(target_fit[0]*conversion),
                median_control_microjy=float(np.median(distribution)*conversion),
                control_scatter_microjy=float(mad_std(distribution)*conversion),
                control_rms_microjy=float(np.std(distribution,ddof=1)*conversion))


def muse_audit(path, receipt, gaia, sky, out, record, white_path, optical_neighbors):
    if sha(path)!=receipt['cutout_sha256']:
        raise ValueError('MUSE cutout digest mismatch')
    with fits.open(path,memmap=True) as f:
        header, h = f[0].header, f['DATA'].header
        data, var = f['DATA'].data,f['STAT'].data
        if (h.get('BUNIT')!='10**(-20)*erg/s/cm**2/Angstrom'
                or header.get('SPECSYS')!='BARYCENT' or h.get('CTYPE3')!='AWAV'):
            raise ValueError('Unexpected MUSE flux units or spectral reference')
        wcs = WCS(h)
        wave=wcs.spectral.pixel_to_world(np.arange(data.shape[0])).to_value(u.AA)
        at=Time(header['DATE-OBS'],scale='utc')
        epoch=float(at.jyear)
        from astropy.wcs.utils import proj_plane_pixel_scales
        with fits.open(white_path,memmap=True) as white_hdus:
            layer=next(hdu for hdu in white_hdus if hdu.data is not None and hdu.data.ndim==2)
            reference_wcs=WCS(layer.header).celestial
            anchors, shift, fwhm_ref, residual, detections = registration(
                np.asarray(layer.data,dtype=float), reference_wcs, gaia, epoch)
        xx_scale=float(proj_plane_pixel_scales(wcs.celestial)[0])
        reference_scale=float(proj_plane_pixel_scales(reference_wcs)[0])
        fwhm=fwhm_ref*reference_scale/xx_scale
        yy,xx=np.indices(data.shape[1:])
        predicted=np.array(wcs.celestial.world_to_pixel(sky))
        raw_in_reference=np.array(reference_wcs.world_to_pixel(sky))
        position=reference_wcs.pixel_to_world(*(raw_in_reference+shift))
        target=np.array(wcs.celestial.world_to_pixel(position))
        matches=np.array([(d['x'],d['y']) for d in detections])
        use=np.linalg.norm(matches-(raw_in_reference+shift),axis=1)<35
        sky_others=reference_wcs.pixel_to_world(*matches[use].T)
        peers=np.column_stack(wcs.celestial.world_to_pixel(sky_others))
        separation=np.linalg.norm(peers-target,axis=1)
        nearest_white=float(np.min(separation))*xx_scale*3600 if len(separation) else None
        peers=peers[(separation>2.5)&(separation<26)]
        estimates=extract(data,var,wave,xx,yy,target,peers,fwhm)
        narrow=extract(data,var,wave,xx,yy,target,peers,.88*fwhm)
        broad=extract(data,var,wave,xx,yy,target,peers,1.12*fwhm)
        result=dict(exptime_seconds=float(header['EXPTIME']), exposure_utc=at.isot,
                    wave_range_angstrom=[float(wave[0]),float(wave[-1])],
                    spectral_frame=header['SPECSYS'], wavelength_convention=h['CTYPE3'],
                    input_flux_density_unit=h['BUNIT'], anchors=anchors,
                    translation_reference_px=shift.tolist(), registration_rms_reference_px=residual,
                    registration_rms_arcsec=float(residual*reference_scale*3600),
                    reference_plate_scale_arcsec=reference_scale*3600,
                    cutout_plate_scale_arcsec=xx_scale*3600,
                    nearest_prominent_muse_source_arcsec=nearest_white,
                    raw_wcs_target_px=predicted.tolist(), registered_target_px=target.tolist(),
                    adopted_fwhm_px=fwhm, companions_px=peers.tolist(), modes={})
        spectra={'nominal':estimates,'narrow_psf':narrow,'broad_psf':broad}
        local={mode:local_extract(data,var,wave,target,fwhm,mode)
               for mode in ('quadratic_psf','aperture_0p6','aperture_0p8')}
        spectra.update(local)
        extra=[]
        for item in optical_neighbors:
            row=item['row']
            pos=SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
            xy=np.array(reference_wcs.world_to_pixel(pos))+shift
            xy=np.array(wcs.celestial.world_to_pixel(reference_wcs.pixel_to_world(*xy)))
            possible=np.vstack([peers,*[r['pixel'] for r in extra]])
            if np.all(np.linalg.norm(possible-xy,axis=1)>.50/(xx_scale*3600)):
                extra.append(dict(catalog_id=item['id'],pixel=xy.tolist(),
                                  separation_arcsec=item['separation_arcsec']))
        if extra:
            extended=np.vstack([peers,*[r['pixel'] for r in extra]])
            spectra['optical_neighbor_psf']=extract(data,var,wave,xx,yy,target,extended,fwhm)
        result['additional_SMASH_neighbors']=extra
        result['continuum_controls']=continuum_controls(data,var,wave,target,peers,fwhm)
        for mode,a in spectra.items():
            result['modes'][mode]=dict(continuum=[band_result(wave,a,lo,hi) for lo,hi in WIDE_WINDOWS],
                            spectral_features={feat:band_result(wave,a,*window)
                                               for feat,window in FEATURE_WINDOWS.items()})
        with (out/'muse_forced_spectrum.csv').open('w', newline='') as stream:
            writer=csv.writer(stream)
            fields=['air_wavelength_angstrom','flux_density_1e-20_cgs_per_angstrom',
                             'formal_error_residual_scaled_1e-20_cgs_per_angstrom','spatial_residual_scale',
                             'background_flux_density_native_units','narrow_psf_flux_density_1e-20_cgs',
                             'broad_psf_flux_density_1e-20_cgs',
                             'local_quadratic_psf_flux_density_1e-20_cgs',
                             'local_aperture_0p6_flux_density_1e-20_cgs',
                             'local_aperture_0p8_flux_density_1e-20_cgs']
            optional=[spectra['optical_neighbor_psf'][:,0]] if extra else []
            if extra:
                fields.append('optical_neighbor_psf_flux_density_1e-20_cgs')
            writer.writerow(fields)
            for row in zip(wave,*estimates.T,narrow[:,0],broad[:,0],
                           *(arr[:,0] for arr in local.values()),*optional,strict=True):
                writer.writerow([float(v) if np.isfinite(v) else '' for v in row])
        result['velocity_and_gravity_usable'] = all(sum(
            bool(x and x['median_per_wavelength_sample_snr'] >= 5)
            for x in result['modes'][mode]['spectral_features'].values())>=2
            for mode in ('nominal','quadratic_psf','aperture_0p6','aperture_0p8'))
        result['fraction_wavelength_samples_extracted']=float(np.isfinite(estimates[:,0]).mean())
        record('extract_registered_MUSE_spectrum','succeeded',ivoid=receipt['ivoid'],
               anchors=sum(r['used'] for r in anchors),
               fraction_extracted=result['fraction_wavelength_samples_extracted'],
               gravity_velocity_usable=result['velocity_and_gravity_usable'])
        return result
