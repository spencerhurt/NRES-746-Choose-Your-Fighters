# - import packages
import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.cm import nipy_spectral

import pymc as pm
import arviz as az

import multiprocessing as mp

from pathlib import Path


if __name__ == "__main__":
    mp.set_start_method('spawn', force=True)

    # - read and process data
    x = pd.read_csv('80g_processed.csv')
    x = x.fillna(0.0)

    e = pd.read_csv('env_predictors.csv')

    salinities = []
    yrs_since_fires = []
    winter_ppts = []
    winter_dd0s = []
    mean_cmds = []
    temp_sd_10yrs = []
    for i in range(len(x.PlotID)):
        name = x.PlotID[i]
        e_sub = e[e['PlotID'] == name].reset_index()
        if len(e_sub) == 0:
            e_sub = e[e['PlotID'] == name[:-1]].reset_index()
        salinities.append(e_sub['salinity'][0])
        yrs_since_fire = e_sub['yrs_since_fire'][0]
        if np.isnan(yrs_since_fire):
            yrs_since_fires.append(200)
        else:
            yrs_since_fires.append(yrs_since_fire)
        winter_ppts.append(e_sub['winter_ppt'][0])
        winter_dd0s.append(e_sub['winter_dd0'][0])
        mean_cmds.append(e_sub['mean_cmd_10yr'][0])
        temp_sd_10yrs.append(e_sub['temp_sd_10yr'][0])

    salinities = np.array(salinities)
    yrs_since_fires = np.array(yrs_since_fires)
    winter_ppts = np.array(winter_ppts)
    winter_dd0s = np.array(winter_dd0s)
    mean_cmds = np.array(mean_cmds)
    temp_sd_10yrs = np.array(temp_sd_10yrs)
    x['salinities'] = (salinities - np.mean(salinities)) / np.std(salinities)
    x['DayVisited'] = x['DayVisited'] / 365
    x['yrs_since_fire'] = (yrs_since_fires - np.mean(yrs_since_fires)) / np.std(yrs_since_fires)
    x['winter_ppt'] = (winter_ppts - np.mean(winter_ppts)) / np.std(winter_ppts)
    x['winter_dd0'] = (winter_dd0s - np.mean(winter_dd0s)) / np.std(winter_dd0s)
    x['mean_cmd'] = (mean_cmds - np.mean(mean_cmds)) / np.std(mean_cmds)
    x['temp_sd'] = (temp_sd_10yrs - np.mean(temp_sd_10yrs)) / np.std(temp_sd_10yrs)

    s = []
    for name in x.columns:
        if ('cover' in name) and ('Bromus tectorum' not in name):
            s.append(name[:-6])

    abundances = np.zeros((len(x),len(s)))
    ranges = []
    mins = []
    for i in range(len(s)):
        abundances[:,i] = x[s[i] + ' cover'] 
        
    brte_biomass = x['Bromus tectorum cover'] * x['Bromus tectorum height']


    # - fit model
    with pm.Model() as covariates:

        # - noninformative priors
        # - logit function for binomial probability of non-zero biomass
        logit_intercept = pm.Normal('logit_intercept', mu=0, sigma=50)
        logit_salinity = pm.Normal('logit_salinity', mu=0, sigma=50)
        #logit_day = pm.Normal('logit_day', mu=0, sigma=50)
        logit_fire = pm.Normal('logit_fire', mu=0, sigma=50)
        logit_ppt = pm.Normal('logit_ppt', mu=0, sigma=50)
        logit_dd0 = pm.Normal('logit_dd0', mu=0, sigma=50)
        logit_cmd = pm.Normal('logit_cmd', mu=0, sigma=50)
        logit_temp = pm.Normal('logit_temp', mu=0, sigma=50)
        #logit_salinity_q = pm.Normal('logit_salinity_q', mu=0, sigma=50)
        #logit_day_q = pm.Normal('logit_day_q', mu=0, sigma=50)
        #logit_fire_q = pm.Normal('logit_fire_q', mu=0, sigma=50)
        #logit_ppt_q = pm.Normal('logit_ppt_q', mu=0, sigma=50)
        #logit_dd0_q = pm.Normal('logit_dd0_q', mu=0, sigma=50)
        #logit_cmd_q = pm.Normal('logit_cmd_q', mu=0, sigma=50)
        #logit_temp_q = pm.Normal('logit_temp_q', mu=0, sigma=50)
        p = pm.Deterministic('p', pm.math.invlogit(logit_intercept 
                                                    + logit_salinity*x['salinities'] 
                                                    #+ logit_day*x['DayVisited'] 
                                                    + logit_fire*x['yrs_since_fire'] 
                                                    + logit_ppt*x['winter_ppt'] 
                                                    + logit_dd0*x['winter_dd0'] 
                                                    + logit_cmd*x['mean_cmd'] 
                                                    + logit_temp*x['temp_sd']))
                                                    #+ logit_salinity_q*x['salinities']**2 + logit_day_q*x['DayVisited']**2 + logit_fire_q*x['yrs_since_fire']**2 + logit_ppt_q*x['winter_ppt']**2 + logit_dd0_q*x['winter_dd0']**2 + logit_cmd_q*x['mean_cmd']**2 + logit_temp_q*x['temp_sd']**2))

        # - gamma distribution for non-zero biomass
        shape = pm.Uniform('shape', lower=0, upper=30)
        # - intrinsic biomass
        lam_int = pm.Uniform('lam_int', lower=-10, upper=np.log(5*np.max(brte_biomass)))
        #lam_sal_l = pm.Normal('lam_sal_l', mu=0, sigma=50)
        #lam_sal_q = pm.Normal('lam_sal_q', mu=0, sigma=50)
        lam_day_l = pm.Normal('lam_day_l', mu=0, sigma=50)
        lam_day_q = pm.Normal('lam_day_q', mu=0, sigma=50)
        lam_fire_l = pm.Normal('lam_fire_l', mu=0, sigma=50)
        lam_fire_q = pm.Normal('lam_fire_q', mu=0, sigma=50)
        lam_ppt_l = pm.Normal('lam_ppt_l', mu=0, sigma=50)
        lam_ppt_q = pm.Normal('lam_ppt_q', mu=0, sigma=50)
        lam_dd0_l = pm.Normal('lam_dd0_l', mu=0, sigma=50)
        lam_dd0_q = pm.Normal('lam_dd0_q', mu=0, sigma=50)
        lam_cmd_l = pm.Normal('lam_cmd_l', mu=0, sigma=50)
        lam_cmd_q = pm.Normal('lam_cmd_q', mu=0, sigma=50)
        lam_temp_l = pm.Normal('lam_temp_l', mu=0, sigma=50)
        lam_temp_q = pm.Normal('lam_temp_q', mu=0, sigma=50)
        lam = pm.Deterministic('lambda', lam_int #+ lam_sal_l*x['salinities'] + lam_sal_q*x['salinities']**2
                                                 + lam_day_l*x['DayVisited'] + lam_day_q*x['DayVisited']**2
                                                + lam_fire_l*x['yrs_since_fire'] + lam_fire_q*x['yrs_since_fire']**2
                                                + lam_ppt_l*x['winter_ppt'] + lam_ppt_q*x['winter_ppt']**2
                                                + lam_dd0_l*x['winter_dd0'] + lam_dd0_q*x['winter_dd0']**2
                                                + lam_cmd_l*x['mean_cmd'] + lam_cmd_q*x['mean_cmd']**2
                                                + lam_temp_l*x['temp_sd'] + lam_temp_q*x['temp_sd']**2)
        # - competitive effects
        alpha_int = pm.Normal('alpha_int', mu=0, sigma=5, shape=len(s))
        alpha_ppt_l = pm.Normal('alpha_ppt_l', mu=0, sigma=5, shape=len(s))
        #alpha_ppt_q = pm.Normal('alpha_ppt_q', mu=0, sigma=5, shape=len(s))
        #alpha_dd0_l = pm.Normal('alpha_dd0_l', mu=0, sigma=5, shape=len(s))
        #alpha_dd0_q = pm.Normal('alpha_dd0_q', mu=0, sigma=5, shape=len(s))
        #alpha_cmd_l = pm.Normal('alpha_cmd_l', mu=0, sigma=5, shape=len(s))
        #alpha_cmd_q = pm.Normal('alpha_cmd_q', mu=0, sigma=5, shape=len(s))
        #alpha_temp_l = pm.Normal('alpha_temp_l', mu=0, sigma=5, shape=len(s))
        #alpha_temp_q = pm.Normal('alpha_temp_q', mu=0, sigma=5, shape=len(s))
        #alpha_sal_l = pm.Normal('alpha_sal_l', mu=0, sigma=5, shape=len(s))
        #alpha_sal_q = pm.Normal('alpha_sal_q', mu=0, sigma=5, shape=len(s))

        
        # - modeled gamma mean
        mu = pm.Deterministic('mu', pm.math.exp(lam - (pm.math.matmul(abundances, alpha_int)
                                                        #+ pm.math.matmul(abundances, alpha_cmd_l)*x['mean_cmd']))) #+ pm.math.matmul(abundances, alpha_cmd_q)*x['mean_cmd']**2
                                                        + pm.math.matmul(abundances, alpha_ppt_l)*x['winter_ppt'])))# + pm.math.matmul(abundances, alpha_ppt_q)*x['winter_ppt']**2
                                                        #+ pm.math.matmul(abundances, alpha_dd0_l)*x['winter_dd0'] + pm.math.matmul(abundances, alpha_dd0_q)*x['winter_dd0']**2)))
                                                        #+ pm.math.matmul(abundances, alpha_temp_l)*x['temp_sd']))) #+ pm.math.matmul(abundances, alpha_temp_q)*x['temp_sd']**2
                                                        #+ pm.math.matmul(abundances, alpha_sal_l)*x['salinities'])))# + pm.math.matmul(abundances, alpha_sal_q)*x['salinities']**2)))

        # - likelihood
        pm.ZeroInflatedGamma(name='hurdlegamma', psi=p, alpha=shape, beta=shape/mu, observed=brte_biomass)

        # - run sampler
        idata = pm.sample(cores=4, tune=3000, draws=3000, step=pm.NUTS(target_accept=.9))
        pm.compute_log_likelihood(idata)
        path = Path('Posteriors/best-inflated.nc')
        idata.to_netcdf(path)