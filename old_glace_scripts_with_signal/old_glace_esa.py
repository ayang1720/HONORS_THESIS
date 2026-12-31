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

def alternate_correlation_function(X1d,R2d,number_of_ensembles):

    X1d_mean=np.mean(X1d)
    #X1d has shape (500)
    #X1d_mean has shape (1)
    R2d_mean=np.mean(R2d, axis=-1)
    #R2d has shape (40962,500)
    #R2d_mean has shape (40962)
    X1d_pert = X1d - X1d_mean
    #X1d_pert has shape (500)
    R2d_pert = (R2d.T - R2d_mean).T
    #R2d_pert has shape (40962,500)
    covariance1 = np.sum( X1d_pert * R2d_pert, axis=-1) / (number_of_ensembles-1)
    #variance over axis -1 means we're finding the variance across ensemble members, which is correct!
    
    #below is the above line, but in loop form (to investigate invalid value in scalar divide)
    summation=0
    for i in range(number_of_ensembles):
        this_sum=X1d_pert[i]*R2d_pert[:,i]
        summation+=this_sum
    covariance2=summation/(number_of_ensembles-1)
    print(np.array_equal(covariance1,covariance2))

    std_X = np.std( X1d, ddof=1 ) #size (1)
    std_R = np.std( R2d, ddof=1, axis=-1 ) #size (40962)
    correlation1 = covariance1 / ( std_X * std_R)
    #std_X and std_R are both divided by sqrt(number_of_ensembles-1) already
    #since covariance contains a divide by degrees of freedom term, it cancels out

    correlation2 = np.empty(ncells,dtype=object)
    for i in range(ncells):
        #print(i)
        correlation2[i]=covariance1[i]/(std_X*std_R[i])

    print(np.array_equal(correlation1,correlation2)) #returns false; why?
    #print(correlation1)
    #print(correlation2)
    number_of_cells_different=0
    array_of_cells_that_are_different=np.zeros(1709)
    array_of_cells_that_are_different=array_of_cells_that_are_different.astype(int) #makes it into an int array
    j=0
    for i in range(ncells):
        if correlation1[i]!=correlation2[i]:
            number_of_cells_different+=1
            array_of_cells_that_are_different[j]=i
            j+=1
    print(number_of_cells_different)
    '''
    for i in range(1709):
        print(array_of_cells_that_are_different[i])
        print(correlation1[array_of_cells_that_are_different[i]])
        print(correlation2[array_of_cells_that_are_different[i]])
    '''
    #the numbers contained in the array_of_cells_that_are_different are all nan
    #every value in correlation 1 and correlation 2 is the same
    for i in array_of_cells_that_are_different:
        print(i)
        print(covariance1[i])
        print(std_R[i])

    #when std_R==0, that means that that 1 cell out of 40962 has the same value in every ensemble member
    #NOTE: what to do about those values? do i consider those correlations to be zero? ask dr. chan.
    #covariance uses x1d pert and r2d pert

    '''
    print("is anything in x1d zero")
    print(np.any(X1d_pert == 0))
    '''
    '''
    print("is anything in r2d zero")
    print(np.any(R2d_pert == 0))
    '''

    #R2d_pert is zero for a cell if the value at that cell is exactly equal to the mean across ensemble members
    #if smois==0 for every ensemble, then that happens easily
    #even if covariance is 0, that won't cause an issue in scalar divide; only std_R being zero matters

    #covariance is an array of size 40962
    #denominator of the correlation assignment line is an array of size 40962
    #correlation array is an array of size 40962

    #NOTE: remember that R2d deals with the RESPONSE variable
    #scalar divide error only occurs for 850 hPa
    #there are some values in the 40962 cells where every single member in the ensemble has the same 850 hPa value
    #that makes the std_R across ensemble members zero for that cell
    #that might happen if surface pressure at an elevated terrain surface is already below 850 hPa by default
    '''
    for i in array_of_cells_that_are_different:
        for j in range(500):
            print(R2d[i,j])
    '''
    correlation1=np.array(correlation1,dtype=float)

    print(np.shape(correlation1))

    correlation1[np.isnan(correlation1)]=0

    return correlation1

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
    #std_X and std_R are both divided by sqrt(number_of_ensembles-1) already
    #since covariance contains a divide by degrees of freedom term, it cancels out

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
    number_significant_5=0
    number_significant_10=0
    number_significant_20=0
    if np.shape(p)==(5, 40962):
        for i in p[0]:
            if i<=0.05:
                number_significant_5+=1
            if i<=0.10:
                number_significant_10+=1
            if i<=0.20:
                number_significant_20+=1
    else:
        for i in p:
            if i<=0.05:
                number_significant_5+=1
            if i<=0.10:
                number_significant_10+=1
            if i<=0.20:
                number_significant_20+=1
    number_significant_array=np.zeros(3)
    number_significant_array[0]=number_significant_5
    number_significant_array[1]=number_significant_10
    number_significant_array[2]=number_significant_20
    return p,number_significant_array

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
def glace_esa_input_global_arrays(glaced_smois_array,global_arrays,number_of_ensembles,testing):
    correlations=cor(glaced_smois_array,global_arrays.T,number_of_ensembles)
    print('shape of correlation for fdr over correct axis:')
    print(np.shape(correlations))
    #NOTE: returns (40962,)
    pvalues,number_of_significant_cells=pvalue(correlations,number_of_ensembles) #creates an array of pvalues for a specified time/date
    print(np.shape(pvalues))
    return pvalues,number_of_significant_cells

#NOTE: newly added
def glace_esa_input_global_arrays_using_fdr_over_wrong_axis(glaced_smois_array,global_arrays,number_of_ensembles,testing):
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
    pvalues,throwaway_variable=pvalue(correlations,number_of_ensembles) #creates an array of pvalues for a specified time/date
    print(np.shape(pvalues))
    return pvalues[0]

#ONLY THIS FUNCTION ACTUALLY BOTHERS USING THE TESTING BOOLEAN TO FIGURE OUT WHY SCALAR DIVIDE INVALID VALUE
#same as the above function, but returns correlations instead of p-values
def glace_esa_input_global_arrays_correlations(glaced_smois_array,global_arrays,number_of_ensembles,testing):
    if testing==False:
        correlations=cor(glaced_smois_array,global_arrays.T,number_of_ensembles)
    if testing==True:
        correlations=alternate_correlation_function(glaced_smois_array,global_arrays.T,number_of_ensembles)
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
california_mask=(latCell>=32.5)*(latCell<=42)*(lonCell>=(360-124.5))*(lonCell<=(360-114.1))
florida_mask=(latCell>=24.4)*(latCell<=31)*(lonCell>=(360-87.6))*(lonCell<=(360-80))

#constructing the soil moisture array for the entire globe on july 14th
paths=np.empty(number_of_ensembles,dtype='object')
for i in range(number_of_ensembles):
    paths[i]='/fs/ess/PAS2635/LandAir_Predictability/member_'+str((i+1)).zfill(5)+'/diag.2021-07-14_21.00.00.nc'
smois_array=np.zeros((number_of_ensembles,ncells,2))
for i in range(number_of_ensembles):
    fname=paths[i]
    nc=Dataset(fname)
    smois_array[i,:,0]=(np.squeeze(np.array(nc['smois'])))[:,0]
    smois_array[i,:,1]=(np.squeeze(np.array(nc['smois'])))[:,-1]
    nc.close()
    #array of 500 soil moistures, each with ncells=40962, where index 1 is the top layer of soil and 2 is the bottom

#creates an array of size (500,4) for the spatial average of each ensemble's grid of 40962 cells
smois_array_plains=np.empty((number_of_ensembles,4),dtype='object')
smois_array_california=np.empty((number_of_ensembles,4),dtype='object')
smois_array_florida=np.empty((number_of_ensembles,4),dtype='object')
glaced_smois_array=np.empty(number_of_ensembles,dtype='object')

'''
glaced_smois_array[i]=smois_array[i,:][glace_mask]
glaced_smois_array[i]=np.mean(glaced_smois_array[i][glaced_smois_array[i]!=0])

masked_top_layer_plains=smois_array[i,:,0][glace_mask]
smois_array_plains[i,2]=np.mean(masked_top_layer_plains[masked_top_layer_plains!=0])

these two pairs of lines should create the same array, but they don't. how do they differ?
'''

for i in range(number_of_ensembles):

    #old smois_1d array, put back in to save into esa_dict (needs to look at the top layer only!)
    glaced_smois_array[i]=smois_array[i,:,0][glace_mask]
    glaced_smois_array[i]=np.mean(glaced_smois_array[i][glaced_smois_array[i]!=0])

    #each element in each 2d array is an array containing the 1 area averaged soil moisture value for that member
    #np.mean is being applied to what is already an array of 40962 cells, so no need for axis=1 in the argument
    smois_array_plains[i,0]=np.mean(smois_array[i,:,0][glace_mask])
    smois_array_plains[i,1]=np.mean(smois_array[i,:,1][glace_mask])
    smois_array_california[i,0]=np.mean(smois_array[i,:,0][california_mask])
    smois_array_california[i,1]=np.mean(smois_array[i,:,1][california_mask])
    smois_array_florida[i,0]=np.mean(smois_array[i,:,0][florida_mask])
    smois_array_florida[i,1]=np.mean(smois_array[i,:,1][florida_mask])

    masked_top_layer_plains=smois_array[i,:,0][glace_mask]
    masked_bottom_layer_plains=smois_array[i,:,1][glace_mask]
    masked_top_layer_california=smois_array[i,:,0][california_mask]
    masked_bottom_layer_california=smois_array[i,:,1][california_mask]
    masked_top_layer_florida=smois_array[i,:,0][florida_mask]
    masked_bottom_layer_florida=smois_array[i,:,1][florida_mask]

    smois_array_plains[i,2]=np.mean(masked_top_layer_plains[masked_top_layer_plains!=0])
    smois_array_plains[i,3]=np.mean(masked_bottom_layer_plains[masked_bottom_layer_plains!=0])
    smois_array_california[i,2]=np.mean(masked_top_layer_california[masked_top_layer_california!=0])
    smois_array_california[i,3]=np.mean(masked_bottom_layer_california[masked_bottom_layer_california!=0])
    smois_array_florida[i,2]=np.mean(masked_top_layer_florida[masked_top_layer_florida!=0])
    smois_array_florida[i,3]=np.mean(masked_bottom_layer_florida[masked_bottom_layer_florida!=0])

case1=smois_array_plains[:,0]
case2=smois_array_plains[:,1]
case3=smois_array_plains[:,2]
case4=smois_array_plains[:,3]
case5=smois_array_california[:,0]
case6=smois_array_california[:,1]
case7=smois_array_california[:,2]
case8=smois_array_california[:,3]
case9=smois_array_florida[:,0]
case10=smois_array_florida[:,1]
case11=smois_array_florida[:,2]
case12=smois_array_florida[:,3]

esa_dict={}
esa_dict['smois_1d']=glaced_smois_array #500 smois values
esa_dict['lat_1d']=latCell #40962 lat cells
esa_dict['lon_1d']=lonCell #40962 lon cells
esa_dict['case1']=case1 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case2']=case2 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case3']=case3 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case4']=case4 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case5']=case5 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case6']=case6 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case7']=case7 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case8']=case8 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case9']=case9 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case10']=case10 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case11']=case11 #500 area-averaged smois grids, 1 for each ensemble member
esa_dict['case12']=case12 #500 area-averaged smois grids, 1 for each ensemble member

print(glaced_smois_array[250:270])
print(case1[250:270])
print(case2[250:270])
print(case3[250:270])
print(case4[250:270])
print(case5[250:270])
print(case6[250:270])
print(case7[250:270])
print(case8[250:270])
print(case9[250:270])
print(case10[250:270])
print(case11[250:270])
print(case12[250:270])

print("case 1 and original smois array")
print(np.all(case1==glaced_smois_array))
print("case 1 and 3")
print(np.all(case1==case3))
print("case 2 and 4")
print(np.all(case2==case4))
print("case 5 and 7")
print(np.all(case5==case7))
print("case 6 and 8")
print(np.all(case6==case8))
print("case 9 and 11")
print(np.all(case9==case11))
print("case 10 and 12")
print(np.all(case10==case12))

#these are all the same, so we only need 1,2,5,6,9,10

print(np.shape(case1))
print(np.shape(case2))
print(np.shape(case3))
print(np.shape(case4))
print(np.shape(case5))
print(np.shape(case6))
print(np.shape(case7))
print(np.shape(case8))
print(np.shape(case9))
print(np.shape(case10))
print(np.shape(case11))
print(np.shape(case12))

pickle.dump(esa_dict,open('old_ESA.pkl','wb'))