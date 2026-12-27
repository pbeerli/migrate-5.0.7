################################################################################
# Parmfile for Migrate 5.0(git:v5.0-33-g6ee9998-dirty)-March-20-2021
# DO NOT REMOVE THE FIRST TWO LINES!
#
# generated automatically on
# Sat Nov  6 14:58:02 2021
#
# please report problems to Peter Beerli
#  email: beerli@fsu.edu
#  http://popgen.sc.fsu.edu/migrate.html
################################################################################
#
################################################################################
# General options
################################################################################
#
# Interactive or batch job usage
#   Syntax: menu= < YES | NO > 
# For batch runs it needs to be set to NO
menu=YES
#
# Specification of length of names of individuals (default=10)
#    Syntax: nmlength=<INTEGER between 0 .. 30>
nmlength=10
#
#
# If you long runs fails because of timelimits
# AND you have specified bayes-allfile=YES....
# then you can recover and continue
# by setting recover to yes, default is NO
# This option fails if your bayesallfile is complete!
# At the moment, I have no experience about failure rate etc. [March 30 2015]
#          recover=<YES | NO> 
#
################################################################################
# Data options
################################################################################
#
# Several different main datatypes are possible:
# INFINITE ALLELE: usable for electrophoretic markers,
#                  other markers with unknown mutation model
# STEPWISE MUTATION: usable for microsatellite data or
#                  other markers with stepwise change
#                  from one allele to another
#                  [singlestep versus multistep model, see micro-submodel option]
# FINITE SITES MUTATION: standard DNA/RNA sequence mutation
#                  model, usable for DNA or RNA contiguous
#                  sequences or variable sites only (SNP)
#-------------------------------------------------------------------------------
# INFINITE ALLELE
#  Syntax: datatype=ALLELICDATA 
#          include-unknown=<YES | NO> with YES unknown alleles
#                are included into analysis, NO is the default
#
#-------------------------------------------------------------------------------
#
# STEPWISE MUTATION
#  Syntax: datatype=<MICROSATELLITEDATA | BROWNIANDATA
#                MICRO specifies the standard stepwise mutation
#                model, the BROWNIAN is an approximation to this
#          FOR 99% of all cases BROWNIAN WILL BE FASTEST AND 'BEST'
#          for MICRO several suboptions are available, again use BROWNIAN! 
#          micro-submodel=<1|2:{tune,pinc}>
#                 1 means singlestep mutation model (this is the default and the standard
#                 2 is the Multistep model (see Watkins 2007 TPB, section 4.2) it needs
#                   two parameters: tune specifies how close the model is to a singlestep model
#                   so tune=0 --> singlestep, tune=1 --> infinite allele model;
#                   the second parameter defines the probability that the repeat number
#                   is increasing, this value cannot be larger than 0.666, I suggest 0.5.
#                   Example: micro-submodel=2:{0.5,0.5}
#          micro-threshold=<INTEGER> Default is 10 [MICRO only, NEEDS TO BE EVEN!],
#                smaller values speed up analysis, but might also
#                crash, large values slow down analysis considerably.
#                Change this value only when you suspect that your
#                data has huge gaps in repeat length.
#          include-unknown=<YES | NO> with YES unknown alleles
#                are included into analysis, NO is the default
#
#-------------------------------------------------------------------------------
#
# FINITE SITES MUTATION
#  Syntax: datatype=<SEQUENCEDATA | NUCLEOTIDE
#         SEQENCEDATA: typical linked stretches of DNA, for example mtDNA
#         NUCLEOTIDE: linked DNA stretches, all invariable sites removed
#
#          freqs-from-data=<YES | NO: freq(A), freq(C), freq(G), freq(T)>
#                calculate the prior base frequencies from the data,
#                or specify the frequencies
#          ttratio=<RATIO1 RATIO2 ....> Default is 2.0,
#                ratio between transitions and transversions.
#          seqerror-rate=<{VALUE,VALUE,VALUE,VALUE}|Estimate:1|4> Default is 0.0, typical values for ABI 3700 
#                sequencers after base calling are around 0.001 (1/650)
#          categories=<VALUE:CATFILE> The categories are integers or letters
#                specified in file called CATFILE, this assumes that all
#                sites belong to known categories, this can be used to
#                weight third positions etc.
#          rates=<VALUE1 VALUE2 ...> the rates are specified arbitrarily or
#                then are from a Gamma distribution with alpha=x, currently
#                 the alpha value gets lost and is not recorded in the parmfile
#          prob-rates=<RATE2 RATE1 ... > These rates can be arbitrary or 
#                generated with gamma-deviated rates and then are derived
#                using Laguerre's quadrature, this should get better
#                results than equal probability methods.
#          autocorrelation=<NO | YES:VALUE> Default is NO
#                autocorrelation makes only sense with rates,
#                VALUE should be >1.0
#          weights=<NO | YES:WEIGHTFILE> The weights are specified
#                in file called WEIGHTFILE, this assumes that all sites
#                belong to known weights, this can be used to weight
#                portions of the sequence etc.
#          fast-likelihood=<YES | NO> Default is NO
#-------------------------------------------------------------------------------
#          population-relabel={assignment for each location in the infile}
#                example is population-relabel={1 2 2}
#          random-subset=number<:seed>
#                allows to subset the dataset randomly, if number > sample in population
#                all samples are taken, if number is smaller then the pop sample is shuffled and
#                and the first number samples are taken.
#                the random number seed guarantees that the
#                same subset is chosen in different runs
datatype=SequenceData
datamodel=JC69
ttratio=2.000000

freqs-from-data=YES 

seqerror-rate={0.000000,0.000000,0.000000,0.000000}
categories=1 #no categories file specified
rates=1: 1.000000 
prob-rates=1: 1.000000 
autocorrelation=NO
weights=NO
recover=NO
fast-likelihood=NO
#
#  inheritance-scalars=<NO|YES:{values for each locus}>
#        these values are multiplied with Theta, for example having
#        two autosomal and a locus on X- and one on Y-chromosome we would give 
#        inheritance-scalars=YES:{1 1 1.33 4.0}
#        # this will scale Theta = 4*N*mu
#        # We can scale differently:
#        inheritance-scalars=YES:{0.25 0.25 0.33 1.00}
#        # this will scale Theta = N*mu all is in scale for Y or mtDNA
#        the first locus is the reference and the combined estimate has its inheritance-scalar
#        if loci are {mtDNA,nucDNA} then {1.0 0.25} --> Theta=N*mu for all
inheritance-scalars=NO
#
#
#    Haplotyping: 
#    Syntax: haplotyping=<YES:<report|no-report> | NO > 
#    If you have diplotype data input two lines per individual marking
#    individual names name:other where name must be on both lines, it will
#    will be used to build the indiviudal database for the haplotyping.
#    If you are not interested in the haplotypes, refrain from reprting the
#    the haplotypes because this will be very time consuming and slows the program
haplotyping=NO
#
#
#       population-relabel={assignment for each location in the infile}
#             example is population-relabel={1 2 2}
population-relabel={1, 1}
#
#  random-subset=number:random_numberseed
#        allows to subset the dataset randomly, if number > sample in population
#        all samples are taken, if number is smaller then the pop sample is shuffled and
#        and the first number samples are taken
#
################################################################################
# Input options
################################################################################
#
# input file location
#   Syntax infile=FILEPATH
infile=infile.gap
#
# Random number seed specification
#   Syntax random-seed=<AUTO | OWN:< seedfile | value >
#      AUTO           uses computer system clock to generate seed
#      OWN:seedfile   uses file seedfile with random number seed
#      OWN:value      uses number value for seed
random-seed=AUTO #OWN:409056271
#
# Specify the title of the run, will be overridden by title in datafile
#    Syntax: title=title text [up to 80 characters]
title=AUTO 
#
#
################################################################################
# Output options
################################################################################
#
# Progress report to the window where the program was started
#    Syntax: progress=<NO | YES>
#          NO       nothing is printed to the console
#          YES      some messages about progress are reported [default]
progress=YES
#
#-------------------------------------------------------------------------------
#
# Recording messages to screen and into logfile
#   Syntax logfile=<NO | YES:logfilename>
#       NONE     no recording of progress
#       logfilename  path to logfile
#   [this is usually a bad choice! Because in batch jobs]
#    the system logs the screen, on macs you can copy the screen,
#    only on windows you may need this; this slows down the run a little
logfile=NO
#
#-------------------------------------------------------------------------------
#
# Print the data as read into the program
#   Syntax print-data=<NO | YES>
print-data=NO
#
#-------------------------------------------------------------------------------
#
# Print output to file [default is outfile]
#   Syntax outfile=outfilename
outfile=outfile-gap
#
#-------------------------------------------------------------------------------
#
# Print output to a PDF file [default is outfile.pdf]
#   Syntax pdf-outfile=outfilename.pdf
pdf-outfile=outfile-gap.pdf
#
#-------------------------------------------------------------------------------
#
# Reduce size of PDF -- print/plot only summaries [default is NO]
#   Syntax pdf-terse=<NO|YES>
pdf-terse=NO
#
#-------------------------------------------------------------------------------
#
# Report M (=migration rate/mutation rate) instead of 4Nm or 2 Nm or Nm
#   Syntax use-M=<NO | YES> Default is YES, the name 4Nm is ambiguous
#      for non-diploid data
use-M=YES
#
#-------------------------------------------------------------------------------
#
# Print tree into treefile
#   Syntax print-tree=< NONE | <ALL | BEST | LASTCHAIN:Increment>:treefile >
#         NONE no tree printed [Default, and only choice using parallel
#         ALL  print all visited genealogies [careful this will be huge]
#         BEST print only the best tree visited
#         LASTCHAIN print all trees in last chain
#         with increment INCREMENT
print-tree=NONE
#
#-------------------------------------------------------------------------------
#
# Print a histogram of the time of migration events for each M(i->j)
#    Syntax  mig-histogram=<NO | <ALL | MIGRATIONEVENTSONLY>:binsize:mighistfile >
#         NO            do not record any events
#         ALL           record migration and coalescence event
#         MIGRATIONEVENTSONLY record only migration events
#         binsize has to be in mutation units, with an average Theta=0.01 try 0.001
# Print a histogram of the parameters through time (skyline plot)
#    Syntax  skyline=<NO | YES | PARAM:n >:binsize:skylinefile >
#         NO            do not calculate parameter estimates through time
#         YES           calculate parameters through time
#         binsize has to be in mutation units, with an average Theta=0.01 try 0.001
#         If the interval is too fine the output will be very noisy
mig-histogram=NO
skyline=NO #needs mig-histogram=ALL:...
#
#
################################################################################
# Parameter start settings
################################################################################
#
#   Syntax: theta=<RANDOM | OWN:<{value} | {value1, value2, ...., valuen} | PRIOR:percentage >
#      migration==<RANDOM | OWN:<{value} | {value1, value2, ...., valuen} | PRIOR:percentage >
#        OWN     starting values are supplied by user
#           {value}   if only one value is supplied then all population
#                     have the same starting value
#           {value1, value2, ..., valuen} each population has its
#                     own starting value, if the number of values is
#                     insuffient, then the last value is the template
#                     for the remaining populations
#        RANDOM  starting parameter is drawn randomely from prior distribution
#        PRIOR   starting parameter is the value at the CDF(percentage) of the prior distribution
#           percentage is a value between 0 and 100
theta=PRIOR:50
migration=PRIOR:10
rate=PRIOR:1
split=PRIOR:10
splitstd=PRIOR:10
#
#-------------------------------------------------------------------------------
# Mutation rate modifiers
#
#   Syntax: mutation=<CONSTANT | ESTIMATE | OWN:loci: rate1 rate2 ... rate_loci>
#      CONSTANT     all loci have same mutation rate
#      ESTIMATE     BAYESIAN estimate: mutation rate is drawn from prior
#      OWN          mutation rate is different for every locus, but fixed
#         :loci: rate1, ...     number of loci, rate of locus 1, locus 2 etc.
#      DATA         mutation rate modifier is deducted from loci in the data
#                   using Watterson's Theta and then scaling all rates Theta_locus/mean(Theta_loci
mutation=CONSTANT
#
#
# Treatment of invariant sequence loci
# Syntax: analyze-loci=<A | F | V>
#         A = analyze all loci (Default!)
#         F = analyze all variable loci and ONE invariant and extrapolate
#         V = analyze only variable loci
analyze-loci=A
#
#-------------------------------------------------------------------------------
#
# Distribution of divergence paramemter
# Syntax: divergence-distrib=<E | N>
#         E = Exponential = use exponential distribution (Default!)
#         N = Normal = use Normal distribution
divergence-distrib=N
#
#-------------------------------------------------------------------------------
#
# Custom migration model
#
#    Syntax: custom-migration={ab..bbab..ba ... a}
#        the {} is a square matrix with values for the population sizes
#        on the diagonal and migration rates or divergences off-diagonal
#        the values _a_ for the diagonal can be any of these:
#        c constant, define the values in the theta option
#        * [or x] free to vary, the default is * for every parameter
#        m mean of theta, this can be a subgroup
#          for example: theta 1-3 are averaged, thetas 4,5 are estimated
#
#        the values _b_ for the migration/divergence rates can be any of these:
#        c       constant, the value needs to be defined in the migration option
#        *       migration rate free to vary, this is the default
#        d       row population is offspring of column population
#        D       row population is offspring of column population with migration
#
#        m       mean of M_ij, this can be a subgroup of migration rates
#                for example the M_1-3i are averaged and M_4,5i are estimated
#        M       means of 4Nm (diploid), 2Nm (haploid), Nm (mtDNA, Y-chromosome)
#        s       symmetric migration rates M
#        S       symmetric migrants 4Nm
#        a,b,c,d,...  any parameter group label for migration and theta
#                this allows using averages of multiple groups [se example]
#        
#        an example for 5 populations could look like this:
#        custom-migration={*s00s
#                          s*s00
#                          0s*s0
#                          00s*s
#                          s00s*}
#        this describes a circular stepping stone model with 5 symmetric rates
#         and independent sizes, a stepping stone with 3 parameters would
#        look like this custom-migration={ma00b bma00 0bma0 00bma a00bm}
#        showing two different migration rates: clockwise and counter-clockwise
#        population splitting example with 3 populations:
#        custom-migration={*D0 **d 00*}
#                     *-----1     1 receives migrants from 2
#                     |MMMMM        and split from 2 
#                  *--------2     2 receives migrants from 1
#                  |                and split from 3
#         ---------*--------3     3 is the persisting ancestor
custom-migration={**}
#
#
#       print the parmfile entry for the population growth parameter setting and labeling
#       0=no growth, other labels are marking growth either individual populations or combinations
#       for example:
#       population-growth={0} # all populations are constant
#       population-growth={1} # all populations are exponentially growing with the same growth rate
#       population-growth={1 2 3} # all 3 populations are growing with individual rates, if there are more than
#                                 # than 3 populations, pop 4 etc will grow in lockstep with 3
#       population-growth={1 0 1} # population 1 and 3 grow in lockstep, population 2 is constant in size.
population-growth={0}
#
# Influence of geography on migration rate
# a distance matrix between populations changes the migration rate matrix so that
# (genetic?) migration rates =  inferred migration rate / distance ~ a dispersion coefficient
# the geofile contains a number of populations, names for populations (10 characters), they
# need to be in order of the dataset. And the distances between the populations, they do not
# need to be symmetric; useful distances are relative to 1.0
# for example using km with large distances may lead to very large
# values since they are per distance unit.
#    Syntax: geo:<NO | YES:filename>
#             NO       distances among populations are considered to be 1 [all equal]
#             YES      distances are read from a file
geo=NO
#
#
################################################################################
# Search strategies
################################################################################
#
# Bayesian MCMC Strategy method
#       updatefreq=VALUE VALUE VALUE VALUE
#         VALUE is a ratio between 0 and 1
#               ratio of how many times the genealogy is updated compared to the parameters
#               If the value is 0.4 in a 2-population scenario and with 1000000 steps
#               The tree will be evaluated 400000 times, Theta_1, Theta_2, M_21, and M_12
#               will be each evaluated 125000 times. The second value is the ratio for parameter
#               updates, and the third value is the frequency of hapltype updates.
#               the fourth values is for assignment of individual updates
#               The values do not need add up to 1.0 but will be recalculated to do so
#               For example: 1.0 2.0 0.1 0.0 results in 0.32 treeupdates 0.65 parameter 
#               updates and 0.03 haplotype updates
#        bayes-posteriorbins=VALUE VALUE
#            VALUE      is the number of bins in the posterior distribution histogram for Theta or M
#        bayes-posteriormaxtype=< ALL | P99 | MAXP99 | TOTAL >
#            ALL        plots the WHOLE prior-parameter range
#            P99        plots from the minimum prior range value to
#                       the 99% percentile value of EACH parameter
#            MAXP99     sets all axes from minimum to the maximal
#                       99% percentile value of ALL parameter
#            TOTAL      plots from the minimum prior range value to
#                       the 100% percentile value of EACH parameter
#        bayes-file=<YES:FILENAME|NO>
#            FILENAME is the name of the file that will contain
#                    the results for the posterior distribution
#        bayes-allfile=<<YES|TEMP>:INTERVAL:FILENAME|NO>
#            FILENAME is the name of the file that will contain
#                    all parameters of the posterior distribution [HUGE]
#            INTERVAL is the interval at which all parameters are written to file

#     PROPOSAL:
#        bayes-proposals= THETA < SLICE | METROPOLIS >
#        bayes-proposals= MIG < SLICE | METROPOLIS >
#               SLICE uses the slice sampler to propose new parameter values
#               METROPOLIS uses the Metropolis-Hastings sampler
#               (this is done for each parameter group: THETA or MIGration)
#     PRIORS:
#        Priors can be set for each parameter
#        There are several ways to set: a. old format, b. new format for all, c. individual
#        bayes-priors= FORCE <PRIORdistribution priorvalues> # a. all in FORCE
#        bayes-priors= FORCE * * <PRIORdistribution priorvalues> # b. all in FORCE
#        bayes-priors= FORCE from to <PRIORdistribution priorvalues> # c. individual,
#                                    from and to are population numbers
#        FORCE is one of THETA, MIG, RATE, SPLIT, or SPLITSTD
#               THETA is used for population size parameters
#               MIG is used for migration rate parameters
#               RATE is used for evolutionary rate differences (use only with date samples)
#               SPLIT is used for mean of the normal distributed population divergence
#               SPLITSTD is used for the standard deviation of the population divergence
#        PRIORdistribution is one of UNIFORMPRIOR, EXPPRIOR, WEXPPRIOR, GAMMAPRIOR, NORMALPRIOR
#                unipriorvalues: min max delta
#                exppriorvalues: min mean max
#                wexppriorvalues: min mean max delta
#                gammapriorvalues: min mean max alpha
#                normalpriorvalues: min mean max std
#
# Search OPTIONS
#        long-inc=VALUE      VALUE is the number of updates that are not recorded
#        long-sample=VALUE   VALUE is the number of sampled updates
#        burn-in=VALUE       VALUE is the number of updates to discard at the beginning
#        auto-tune=<NO | YES:VALUE>  VALUE the the target acceptance ratio
#                             if value is missing, it is set to 0.44
#        assign=<YES | NO>    YES will assign individuals to populations
#                             with '?' as first character
#
updatefreq=0.500000 0.500000 0.000000 0.000000 #tree, parameter haplotype, timeparam updates
bayes-posteriorbins=1500 1500 1500 1500 1500 
bayes-posteriormaxtype=TOTAL
bayes-file=NO
bayes-allfile=YES:1:bayesallfile-gap
bayes-all-posteriors=NO
bayes-proposals= THETA SLICE Sampler
bayes-proposals= MIG SLICE Sampler
bayes-proposals= DIVERGENCE METROPOLIS-HASTINGS Sampler
bayes-proposals= DIVERGENCESTD METROPOLIS-HASTINGS Sampler
bayes-proposals= GROWTH METROPOLIS-HASTINGS Sampler
bayes-priors= THETA * * UNIFORMPRIOR: 0.000000 0.100000 0.010000 
bayes-priors= MIG * * UNIFORMPRIOR: 0.000000 5000.000000 500.000000 
bayes-priors= RATE * * UNIFORMPRIOR: 0.000000 10000000000.000000 1000000000.000000 
bayes-priors= SPLIT * * UNIFORMPRIOR: 0.000000 0.100000 0.010000 
bayes-priors= SPLITSTD * * UNIFORMPRIOR: 0.000000 0.100000 0.010000 
#
#  Hyper-prior for all parameters
#  The parameter of the prior is drawn from a Gamma distribution with mean and alpha
#  for example:
#    bayes-hyperprior=YES:10000:1.0:5.0
#  uses a hyper prior with the mean of the specified prior
#  and and alpha so that this specifies ~Normal
#
bayes-hyperpriors=NO
#
long-chains=1
long-inc=100
long-sample=5000
burn-in=10000  
auto-tune=YES:0.440000
assign=NO
#
#-------------------------------------------------------------------------------
# Schemes to improve MCMC searching and/or thermodynamic integration
#
# Heating schemes {MCMCMC = MC cubed}
#    Syntax: heating=< NO | <YES | ADAPTIVE>:SKIP:TEMPERATURES
#        NO    No heating
#        YES   heating using TEMPERATURES
#        ADAPTIVE adaptive heating using start TEMPERATURES [fails sometimes!!]
#        SKIP skip that many comparisons, this lengthens the run by SKIP
#            TEMPERATURES    { 1.0, temp1, temp2, temp3 .. tempn}
#     Example: heating=YES:1:{1.0, 1.2, 3.0,1000000.0}
# Heating:  swapping chains
#     Syntax: heated-swap=< YES | NO >
#         YES  swapping of chains enabled [DEFAULT]
#         NO   swapping of chains disabled
#      Example: heated-swap=YES
heating=YES:1:{1.000000,1.500000,3.000000,100000.000000}
heated-swap=YES
#
# Lengthening chain schemes
#    Syntax: moving-steps=< NO | YES:VALUE>
#       VALUE   frequency is between 0..1
moving-steps=NO
#
#
#    Convergence statistic [Gelman and Rubin]
#    Syntax: gelman-convergence=< YES:Pairs|Summary | NO >
#       NO      do not use Gelman's convergence criterium
#       YES     use Gelman's convergence criteria between chain i, and i-1
#               PAIRS reports all replicate pairs
#               SUM   reports only mean and maxima
gelman-convergence=Yes:Sum
#
#    REPLICATON:
#    Syntax: replicate=< NO | YES:<VALUE> >
#       NO     no replication of run
#       YES    replicate run
#           VALUE     number between 2 and many, complete replicates
#   YES:10 is recommended: every replicate starts from its own random genealogy, and the
#   table of convergence compares them; a single chain cannot show that it is stuck.
replicate=YES:10
#
#-------------------------------------------------------------------------------
#
end
