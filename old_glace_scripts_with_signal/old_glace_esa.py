'''
Alex Yang Honors Thesis
/users/PAS3252/ayang1720/HONORS_THESIS
/fs/ess/PAS2635/LandAir_Predictability
/fs/scratch/PAS3252/yang/HONORS_THESIS
'''

#NOTE: on 11/23/26, reran this script after changing number_of_ensembles to 500 (to create 500 smois arrays)

#new version of the convert command 10/31/26
#convert -delay 50 -loop 0 /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/*0.png /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/old_time_series.gif

#new version of the convert command 11/3/26 -> this version plots the plots made using the pickle files for 100 members averaged over 24 days
#convert -delay 50 -loop 0 /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/*_using_pickle_file.png /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/old_time_series_using_pickle_files.gif

#new version of the convert command 11/10/26 -> this version plots the plots made using the pickle files for 100 members averaged over 24 hours
#convert -delay 50 -loop 0 /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/*_hours.png /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/old_time_series_using_pickle_files_averaged_over_24_hours.gif

#new version of the convert command 11/10/26 -> this version plots the plots made using the pickle files for 100 members averaged over 24 days (testing the new function call, does it make the same plot?)
#convert -delay 50 -loop 0 /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/*_days.png /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/old_time_series_using_pickle_files_averaged_over_24_days_2.gif

#new version of the convert command 11/10/26 -> this version plots the plots made using the pickle files for 100 members averaged over 24 hours (testing the new function call, does it make the same plot?)
#convert -delay 50 -loop 0 /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/*_hours.png /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/old_time_series_using_pickle_files_averaged_over_24_hours_2.gif

#new version of the convert command 11/13/26 -> this version plots the 850 hPa plots made using the pickle files for 100 members averaged over 24 hours
#convert -delay 50 -loop 0 /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/850_hPa/*_hours.png /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/850_hPa/850_hPa_old_time_series_using_pickle_files_averaged_over_24_hours.gif

#new version of the convert command 11/13/26 -> this version plots the 850 hPa plots made using the pickle files for 100 members averaged over 24 days
#convert -delay 50 -loop 0 /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/850_hPa/*_days.png /fs/scratch/PAS3252/yang/HONORS_THESIS/timeseries/old_plots/850_hPa/850_hPa_old_time_series_using_pickle_files_averaged_over_24_days.gif


#imports
import pickle
import numpy as np
from netCDF4 import Dataset
from datetime import datetime, timedelta
from scipy.stats import beta, false_discovery_control

#settings
number_of_ensembles=500
ncells=40962
response_variables=['height_500hPa','height_250hPa','rainnc','t2m','q2']
smois_start_time=datetime.strptime('20210714210000','%Y%m%d%H%M%S') #7/14/21 at 21Z
variables_start_time=datetime.strptime('20210801210000','%Y%m%d%H%M%S') #8/1/21 at 21Z

#input: array (5) of response variables names, that get pulled from the .nc file for august 1st
#input: time, the exact datetime object referring to the date/time the file produces
#input: number_of_ensembles,ncells -> 100,40962 in this case
#output: array (5,100,40962) of 100 ensemble runs of 40962 grid cells for each response variable
def construct_array(responses,time,number_of_ensembles,ncells):
    response_variable=responses[0]
    day=time.strftime('%m/%d')
    array_of_global_response_variables=np.zeros((number_of_ensembles,ncells))
    paths=np.empty(number_of_ensembles,dtype='object')
    paths_minus_3_hours=np.empty(number_of_ensembles,dtype='object')
    for i in range(number_of_ensembles):
        datetime=time.strftime('%Y-%m-%d_%H.%M.%S')
        paths[i]='/fs/ess/PAS2635/LandAir_Predictability/member_'+str((i+1)).zfill(5)+'/diag.'+datetime+'.nc'
    for i in range(number_of_ensembles):
        fname=paths[i]
        nc=Dataset(fname)
        datetime=time.strftime('%Y-%m-%d_%H.%M.%S')
        datetime=datetime.replace(" ", "_")
        #finding the average of the response variables over a day
        sum_over_a_day=np.zeros(ncells)
        for k in range(8):
            hour_step=timedelta(k*3)
            itime=time.strptime(datetime,'%Y-%m-%d_%H.%M.%S')
            itime+=hour_step
            jtime=itime.strftime('%Y-%m-%d_%H.%M.%S')
            fname3=fname[:57]+jtime+'.nc'
            ne=Dataset(fname3)
            array_of_global_response_variables[i,:]=(np.squeeze(np.array(ne[response_variable])))
            sum_over_a_day+=array_of_global_response_variables[i,:]
        sum_over_a_day/=8
        array_of_global_response_variables[i,:]=sum_over_a_day
        nc.close()
        ne.close()
        print('day: '+day)
        print('ensemble #'+str(i+1))
    return array_of_global_response_variables

#input:
#X: 100 ensemble members' area averaged soil moisture array july 14th (glace mask)
#R: atmospheric state of 100 values on variable datetime for a single cell (~39281 or 40962,500)
#output:
#correlation: a 1d array representing correlation between X/R -> all values between -1 and 1
#note that for rainnc, certain values have been masked out, so array might have size ~39281

def cor(X1d,R2d,number_of_ensembles):
    X1d_mean=np.mean(X1d)
    R2d_mean=np.mean(R2d, axis=-1)
    X1d_pert = X1d - X1d_mean
    R2d_pert = (R2d.T - R2d_mean).T
    covariance = np.sum( X1d_pert * R2d_pert, axis=-1) / (number_of_ensembles-1)

    std_X = np.std( X1d, ddof=1 )
    std_R = np.std( R2d, ddof=1, axis=-1 )
    correlation = covariance / ( std_X * std_R)

    correlation=np.array(correlation,dtype=float)

    '''if correlation_calculation:
        flag_keep=np.invert(np.isnan(correlation))
        correlation=correlation[flag_keep]'''

    '''print(correlation.shape)
    print(correlation.shape[0])
    for i in range(correlation.shape[0]):
        if (correlation[i]>=0)==False and (correlation[i]<=1)==False:
            if not np.isnan(correlation[i]):
                print(correlation[i])
                print(i)'''

    correlation[np.isnan(correlation)]=0

    return correlation

#input: 1d array of correlations
#output: 1d array of p values
#in this case, we're passing in a 2d array and getting out a 2d array (axis 0 is the 5 state variables)
def pvalue(correlation,number_of_ensembles):
    n=number_of_ensembles
    dist = beta(n/2 - 1, n/2 - 1, loc=-1, scale=2)
    r=correlation
    p=2*dist.cdf(-abs(r))
    p=np.clip(p, 0, 1)
    p=false_discovery_control(p, axis=0, method='by')
    number_significant=0
    if np.shape(p)==(5, 40962):
        for i in p[0]:
            if i<=0.05:
                number_significant+=1
                #print(i)
    else:
        for i in p:
            if i<=0.05:
                number_significant+=1
                #print(i)
    print("number of signifcant cells: "+str(number_significant))
    return p

#input: p-values array, lon array, lat array
#output: p-values array, lon array, lat array, with insignificant cells masked out
def significant_cells(pvalues,lons,lats):
    pvalue_mask=(pvalues<=0.05)
    pvalues=pvalues[pvalue_mask]
    lons=lons[pvalue_mask]
    lats=lats[pvalue_mask]
    return pvalues,lons,lats

#input: glaced smois array, global array, datetime of the simulation, number of ensembles, ncells
#this version of the function takes the completed global arrays as an argument, saving the step of computing
#global_arrays_array has 19 items in it; each item is a 2d array of shape (100,40962)
#output: 2d array of pvalues of the correlation between the glaced smois array on 7/14 and the date specified
def glace_esa_input_global_arrays(glaced_smois_array,global_arrays,number_of_ensembles):
    correlations=cor(glaced_smois_array,global_arrays.T,number_of_ensembles)
    print('shape of correlation for fdr over correct axis:')
    print(np.shape(correlations))
    #NOTE: returns (40962,)
    pvalues=pvalue(correlations,number_of_ensembles) #creates an array of pvalues for a specified time/date
    print(np.shape(pvalues))
    return pvalues

#NOTE: newly added
def glace_esa_input_global_arrays_using_fdr_over_wrong_axis(glaced_smois_array,global_arrays,number_of_ensembles):
    global_arrays=global_arrays
    correlations=np.zeros((len(response_variables),ncells)) #(5,40962) correlation between X/R, should be all values between -1,1
    global_arrays_2d=global_arrays[:,:]
    transposed_global_arrays=global_arrays_2d.T
    ncells_for_this_response=cor(glaced_smois_array,transposed_global_arrays,number_of_ensembles).size
    correlations[:ncells_for_this_response]=cor(glaced_smois_array,transposed_global_arrays,number_of_ensembles) #remaining will be zeros
    print('shape of correlation for fdr over incorrect axis:')
    print(np.shape(correlations))
    #NOTE: returns (5,40962)
    print(correlations[0])
    print(correlations[1])
    print(correlations[2])
    print(correlations[3])
    print(correlations[4])
    #all 5 of these arrays are exactly the same
    pvalues=pvalue(correlations,number_of_ensembles) #creates an array of pvalues for a specified time/date
    print(np.shape(pvalues))
    return pvalues[0]

#same as the above function, but returns correlations instead of p-values
def glace_esa_input_global_arrays_correlations(glaced_smois_array,global_arrays,number_of_ensembles):
    correlations=cor(glaced_smois_array,global_arrays.T,number_of_ensembles)
    return correlations

#script

#constructing the CONUS mask and land mask
fname='/fs/ess/PAS2635/Generalized_Predictability_MPAS/120km_uniform/history.2025-10-01_06.00.00.nc'
nc=Dataset(fname)
latCell=np.array(nc['latCell']) #in radians
lonCell=np.array(nc['lonCell']) #in radians
latCell*=(180/np.pi) #in degrees
lonCell*=(180/np.pi) #in degrees

#constructing the GLACE mask
glace_mask=(latCell>=37)*(latCell<=44)*(lonCell>=(360-104))*(lonCell<=(360-97))

#constructing the soil moisture array for the entire globe on july 14th
paths=np.empty(number_of_ensembles,dtype='object')
for i in range(number_of_ensembles):
    paths[i]='/fs/ess/PAS2635/LandAir_Predictability/member_'+str((i+1)).zfill(5)+'/diag.2021-07-14_21.00.00.nc'
smois_array=np.zeros((number_of_ensembles,ncells))
for i in range(number_of_ensembles):
    fname=paths[i]
    nc=Dataset(fname)
    smois_array[i,:]=(np.squeeze(np.array(nc['smois'])))[:,0]
    nc.close()
    #array of 100 soil moistures, each with ncells=40962

#creates an array of size 100 for each ensemble's glaced smois value
glaced_smois_array=np.empty(number_of_ensembles,dtype='object')
for i in range(number_of_ensembles):
    glaced_smois_array[i]=smois_array[i,:][glace_mask]
    glaced_smois_array[i]=np.mean(glaced_smois_array[i][glaced_smois_array[i]!=0])

esa_dict={}
esa_dict['smois_1d']=glaced_smois_array #500 smois values
esa_dict['lat_1d']=latCell #40962 lat cells
esa_dict['lon_1d']=lonCell #40962 lon cells
pickle.dump(esa_dict,open('old_ESA.pkl','wb'))