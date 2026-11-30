/*------------------------------------------------------
 Maximum likelihood estimation 
 of migration rate  and effectice population size
 using a Metropolis-Hastings Monte Carlo algorithm                            
 -------------------------------------------------------                        
 H A P L O T Y P E   R O U T I N E S 
 
 creates and manipulates data structures for haplotyping.
 
 Peter Beerli
 beerli@fsu.edu

the main function in this file is:

 replaced with the function data.c: 
 read_comments(): read_individuals_dictionary(data, options)
 insert_individual_inlist(): the #% list of individuals and their masks


Copyright 2010 Peter Beerli, Tallahassee FL
 
 This software is distributed free of charge for non-commercial use
 and is copyrighted. Of course, we do not guarantee that the software
 works and are not responsible for any damage you may cause or have.
 
*/
#include <ctype.h>
#include "migration.h"
#include "random.h"
#include "world.h"
#include "tree.h"
#include "mcmc.h"
#include "tools.h"
#include "sighandler.h"
#include "hash.h"
#include "pretty.h"
#include "sequence.h"
#ifdef MPI
#include "migrate_mpi.h"
#endif
#include "haplotype.h"
extern int myID;

//long calc_individual_checksum(int *difference, world_fmt * world, long locus);
long find_inDB(char * thisname, long region, individualDB_fmt *individuals, long numindividuals);
MYREAL extract_showkeys(char **showkeys, int *showvalues, int leaves, int numstates, int i);
long find_in_haplotypingorderDB(char * thisname, haplotyping_orderform_fmt *individuals, long numindividuals);
boolean is_same_sequence(phenotype * xx1, phenotype * xx2, long numpatterns, long numsiterates, long numstates);
boolean is_same_allele(MYREAL ** xx1, MYREAL ** xx2, long numpatterns, long numsiterates, long numstates);
void check_individual_node(char *rawname, node *thenode, long region, world_fmt *world);
void debug_states(individualDB_fmt *w);

// reporting the state changes for each indiviudals
// by counting the number of different states explored for each individual, 
// this could become way too large and may need to be turned off otherwise the system will run out memory
// in these cases perhaps simply printing the string out to a file may help, although that may result in huge files.

void insert_individual_inlist(char *input, data_fmt *data, option_fmt *options)
{
  // #% name: mask1 mask2 ... one mask per locus (the loci are the
  // parenthesized groups of subloci), separated by blanks:
  //   *         resolve the phase of all heterozygous subloci of the locus
  //   0 or -    do not resolve the phase at this locus (keep it as given;
  //             '-' marks a locus without data)
  //   *0*00***  one character per sublocus: the '*' subloci are resolved,
  //             the '0' subloci keep their phase as given, relative to each
  //             other, and anchor the phase of the '*' subloci
  // Loci without a mask (name alone, or fewer masks than loci) are '*'.
  // Individuals without a #% line are not haplotyped.
  // #% forces three characters before the name starts.
  long locus;
  long n = data->numhaplotyping;
  haplotyping_orderform_fmt *h;
  char *input2 = (char *) strdup(input);
  char *colon = strchr(input2, ':');
  char *rest = colon != NULL ? colon + 1 : input2 + strlen(input2);
  char *tok;
  char name[SMALLBUFSIZE];
  if (colon != NULL)
    *colon = '\0';
  haplotype_base_name(input2, name, sizeof(name));
  if (name[0] == '\0')
    usererror("#%% line without an individual name: #%% %s\n", input);
  if (find_in_haplotypingorderDB(name, data->haplotyping_list, n) != -1)
    usererror("Individual %s is twice in the haplotyping list (#%% lines)\n", name);
  data->haplotyping_list = (haplotyping_orderform_fmt *)
    myrealloc(data->haplotyping_list, sizeof(haplotyping_orderform_fmt) * (size_t) (n + 1));
  h = &data->haplotyping_list[n];
  h->key = (char *) mycalloc(SMALLBUFSIZE, sizeof(char));
  strncpy(h->key, name, (size_t) MIN(options->nmlength, SMALLBUFSIZE - 1));
  h->pick = (char **) mycalloc(data->loci, sizeof(char *));
  locus = 0;
  for (tok = strtok(rest, " \t\r\n"); tok != NULL; tok = strtok(NULL, " \t\r\n"), locus++)
    {
      size_t len = strlen(tok);
      size_t k;
      if (locus >= data->loci)
	usererror("#%% %s: more masks than loci (%li)\n", name, data->loci);
      if (len != 1 && len != (size_t) data->subloci[locus])
	usererror("#%% %s: the mask \"%s\" of locus %li has %li characters, use one or one per sublocus (%li)\n",
		  name, tok, locus + 1, (long) len, data->subloci[locus]);
      for (k = 0; k < len; k++)
	if (tok[k] != '*' && tok[k] != '0' && tok[k] != '-')
	  usererror("#%% %s: the mask \"%s\" of locus %li may contain only *, 0 and -\n",
		    name, tok, locus + 1);
      for (k = 0; k < len; k++)
	if (tok[k] == '-')
	  tok[k] = '0';
      if (len == 1 && tok[0] == '*')
	continue;  // NULL: all subloci resolved
      if (len > 1 && strchr(tok, '*') == NULL)
	tok[1] = '\0';  // nothing to resolve: as '0'
      h->pick[locus] = strdup(tok);
    }
  data->numhaplotyping += 1;
  myfree(input2);
}

/// the #% mask of an individual at a locus: NULL resolves all subloci, "0"
/// none (the individual is not haplotyped there), else one character per
/// sublocus
const char *haplotyping_mask(data_fmt *data, long listed, long locus)
{
  if (listed < 0 || listed >= data->numhaplotyping || data->haplotyping_list[listed].pick == NULL)
    return NULL;
  return data->haplotyping_list[listed].pick[locus];
}

/*
void read_individuals_dictionary(char **input, data_fmt * data, option_fmt *options)
{
  while(input[0]=='#')
    {
      switch(input[1])
	{
	case '%':
	  FGETS(*input, LINESIZE, data->infile);
	  insert_individual_inlist(*input, data, options);
	  break;
	case '$': // mutation model -- jump out
	  unread_word(data->infile, *input);
	  break;
	default:      // this is a plain comment
	  FGETS(*input, LINESIZE, data->infile);
	  break;
	}
      read_word(data->infile, *input, NULL);
    }
  unread_word(data->infile, input);
  myfree(input);
}
*/


void  set_individuals_request_haplotyping(world_fmt * world, data_fmt * data, long locus)
{
  individualDB_fmt *ind = world->data->individuals;
  const long last = data->numindividuals[locus];
  long id;
  long i;
  if(data->numhaplotyping>0)
    {
      for(i=0; i<data->numhaplotyping; i++)
	{      
	  id = find_inDB(data->haplotyping_list[i].key, locus, ind, last);
	  if(id != -1)
	    {
	      world->data->individuals[id].targeted=i+1; // plus one because zero is valid
#ifdef DEBUG
	      printf("%s === %s\n",data->haplotyping_list[i].key,  world->data->individuals[id].name);
#endif
	    }
	}
      /*      for(id=0; id<last; id++) 
	{
	  if(world->data->individuals[id].targeted>0)
	    {
	      long l;
	      for(l=0;l<data->subloci[locus];l++)
		{
		  if(data->haplotyping_list[world->data->individuals[id].targeted-1].pick[locus][l]==0)
		    world->data->individuals[id].difference[l] = 0;
		  else
		    world->data->individuals[id].difference[l] = 1;
		}
	      world->data->individuals[id].checksum = calc_individual_checksum(world->data->individuals[id].difference, world, locus);
	    }
	  else
	    {
	      world->data->individuals[id].checksum=0;
	    }
	    }*/
    }
  else
    {
      if(world->data->haplotyping)
	{
	  for(id=0;id<last;id++)
	    {
	      world->data->individuals[id].targeted=world->data->individuals[id].checksum;
	    }
	}
    }
}

/// add a count to a particular haplotype configuration
/// assumes that a key os a string of 01011010 etc
void add_state_counter(hash_fmt **hash, size_t *numhash, float *total, int *states, long numstates, int count)
{
  char *key;
  long i;

  key = (char *) mycalloc((numstates + 1),sizeof(char));

  for(i=0; i<numstates; i++)
    {
      key[i] =  (char) (48+states[i]);
    } 
  key[numstates]='\0';
  int offset = 0;
  insert_hash(key, &offset, (size_t) numstates, (size_t) numstates, count, hash, numhash);
  (*total) += (float) count;
  myfree(key);
}

///
/// combines v alues from complement and destroys content of showkeys_i and _j
/// !!!!!!!!!! pay attention: this destroys showkeys !!!!!!!!!!!!!!!!!!!!!!!!!
MYREAL extract_showkeys(char **showkeys, int *showvalues, int leaves, int numstates, int i)
{
  char *key = showkeys[i];
  MYREAL value = (MYREAL) showvalues[i];
  char * transposed_key = (char *) mycalloc((numstates+1),sizeof(char));
  long j;
  for(j=0;j<numstates;j++)
    {
      transposed_key[j] = key[j]=='0' ? '1' : '0';
    }

  for(j=0; j<leaves; j++)
    {
      if(strncmp(transposed_key, showkeys[j], (size_t) numstates)==0)
	{
	  value += (MYREAL) showvalues[j];
	  showkeys[j][0]='\0';
	  myfree(transposed_key);
	  return value;
	}
    }
  myfree(transposed_key);
  return value;
}


//
// print haplotype states
void print_haplotypes2(char **buffer, long *allocbufsize, long *bufsize, world_fmt *world, long locus, long pop, long ind, boolean fraction)
{
  //long numreplicates = (world->options->replicatenum > 0 ? world->options->replicatenum : 1);
  individualDB_fmt * ii = &world->haplotypes[locus][ind];
  const long keylen = ii->keylength > 0 ? ii->keylength : keylen;
  //  printf("%li>    %li  %li:%-10.10s\n", locus, ind, pop+1, ii->name);
  long namelength = *bufsize;
  int poplen = (world->numpop > 8 ? ((world->numpop > 98) ? 3 : 2) : 1);
  increase_buffer(buffer, allocbufsize, bufsize,LINESIZE);
  /* the MPI transfer (fraction FALSE) needs the full name: the master
     matches it exactly */
  if (fraction)
    *bufsize += mysnprintf(*buffer + *bufsize,LINESIZE,"%*li:%-10.10s\t ", poplen,pop+1, ii->name);
  else
    *bufsize += mysnprintf(*buffer + *bufsize,LINESIZE,"%*li:%s\t ", poplen,pop+1, ii->name);
  namelength = *bufsize - namelength + 1;
  if(ii->total1 != 0.0f)
    {
      char **showkeys, **showkeys2;
      long leaves=0;
      hash_leaves(ii->hash,ii->numhash, &leaves);
      charvec2d(&showkeys,leaves,keylen+1);
      charvec2d(&showkeys2,leaves,keylen+1);
      int *showvalues = (int *) mycalloc(leaves,sizeof(int));
      long z=0;
      int i;
      long lines = *bufsize + HUNDRED - namelength;
      show_hash(ii->hash,ii->numhash, (size_t) keylen, &showkeys,&showvalues,&z);
      long count = 0;
      MYREAL * values = (MYREAL*) mycalloc(leaves,sizeof(MYREAL));
      MYREAL total=0.0;
      for (i=0; i < leaves; i++)
	{
	  if(showkeys[i][0]!='\0')
	    {
	      MYREAL value = extract_showkeys(showkeys,showvalues, (int) leaves, (int) keylen, i);///(MYREAL) numreplicates;
	      strncpy(showkeys2[i],showkeys[i],(size_t) keylen);
	      /* a state and its complement are the same phase (the copies are
		 exchangeable) and were merged above; show the form starting with 0 */
	      if(showkeys2[i][0]=='1')
		{
		  long k;
		  for(k=0;k<keylen;k++)
		    showkeys2[i][k] = (showkeys2[i][k]=='0') ? '1' : '0';
		}
	      values[count] = value;
	      count++;
	      total += value;
	    }
	}
      count=0;
      for (i=0; i < leaves; i++)
	{
	  if(showkeys[i][0]!='\0')
	    {
	      MYREAL value = values[count];
	      count++;
	      if(fraction)
		{
		  if((keylen+7+ *bufsize) > lines)
		    {
		      lines += HUNDRED - namelength;;
		      increase_buffer(buffer, allocbufsize, bufsize,LINESIZE);
		      *bufsize += mysnprintf(*buffer + *bufsize,LINESIZE,"\n\t ");
		      //		  *bufsize += mysnprintf(*buffer + *bufsize,LINESIZE,"\n%-*.*s",namelength, namelength," ");
		    }
		}
	      increase_buffer(buffer, allocbufsize, bufsize,LINESIZE);
	      *bufsize += mysnprintf(*buffer + *bufsize,LINESIZE,"%s:%1.3f ",showkeys2[i], fraction ? value/total : value);
	    }
	}
      if(count==0 || !fraction)
	{
	  // no haplotype tried and recorded
	  increase_buffer(buffer, allocbufsize, bufsize,LINESIZE);
	  *bufsize += mysnprintf(*buffer + *bufsize,LINESIZE,"\n");
	}
      else
	{
	  increase_buffer(buffer, allocbufsize, bufsize,LINESIZE);
	  *bufsize += mysnprintf(*buffer + *bufsize,LINESIZE,"   (%li)\n", (long) total);
	}
      free_charvec2d(showkeys);
      free_charvec2d(showkeys2);
      myfree(showvalues);
    }
  else
    {
      increase_buffer(buffer, allocbufsize, bufsize,LINESIZE);
      *bufsize += mysnprintf(*buffer + *bufsize,LINESIZE,"\n");
    }
}

///
/// print haplotypes() this is a rewrite of the report_states to take into account, replicates distributed loci etc.
/// that will be aggregated to the master,cold node through some other functions ath the end of a replicate or locus.
/// this transfers will be modeled similarly to the histogram transfers [methinks?!not done yet]
void print_haplotypes(char **buffer, long *allocbufsize, long *bufsize, world_fmt* world, data_fmt *data)
{
  //worlddata_fmt *wdata = world->data;
  long ind;
  long locus;
  long pop;
  char *oldname;
  char *newname;
  oldname = (char *) calloc(SMALLBUFSIZE,sizeof(char));//this is 255 char
  newname = (char *) calloc(SMALLBUFSIZE,sizeof(char));//this is 255 char
  *bufsize += mysnprintf(*buffer+ *bufsize,LINESIZE,  "Haplotype states and probabilities\n----------------------------------\n");
  pdf_print_haplotype_title();
  long pdfstartbuf=*bufsize;
  for(locus=0;locus<world->loci;locus++)
    {
      *bufsize += mysnprintf(*buffer+ *bufsize,LINESIZE,  "Locus: %li\n",locus+1);
      for(pop=0;pop<world->numpop;pop++)
	{
	  for(ind=0; ind<world->data->numind[pop][locus]; ind++)	   
	    {
	      // assumes order of names, and second occurrence in tree will
	      // not be used, this seems like a hack but otherwise I nee to extract
	      // or store the pop assignment in the name.
	      haplotype_base_name(data->indnames[pop][ind][locus], newname, SMALLBUFSIZE);
	      if(strcmp(oldname,newname) == 0)
		continue;
	      strcpy(oldname,newname);
		       
	      long id = find_inDB(data->indnames[pop][ind][locus], locus, world->haplotypes[locus], world->numhaplotypes[locus]);
	      /* under MPI the master keeps every individual, also those the
		 workers dropped (fewer than two heterozygous subloci) */
	      if( id != -1 && world->haplotypes[locus][id].total1 > 0.0f)
		{
		  print_haplotypes2(buffer, allocbufsize, bufsize, world, locus, pop, id,TRUE);
		}
	    }
	}
    }
  pdf_print_haplotypes2(*buffer+pdfstartbuf, *bufsize - pdfstartbuf);
  myfree(oldname);
  myfree(newname);
}



void save_haplotypes(world_fmt* world, long locus)
{
  if(world->cold)// && myID==MASTER)
    {
      world->haplotypes[locus] = world->data->individuals;
      world->numhaplotypes[locus] = world->data->numindividuals;
    }
}

void reset_haplotypes(world_fmt* world, long locus)
{
  (void) locus;
  /* the cold chain's records were saved (save_haplotypes()): only forget
     them here; a heated chain's records are freed by the next
     copy_individuals_from_data() */
  if (world->cold)
    {
      world->data->individuals = NULL;
      world->data->individuals_alloc = 0;
    }
  world->data->numindividuals=0;
}

/// the individual part of a tip name: the text before ':' without
/// surrounding blanks ("ARG34:1" -> "ARG34"). Names are compared exactly;
/// substring matching merged ind1 and ind10.
void haplotype_base_name(const char *raw, char *out, size_t outlen)
{
  size_t s = 0;
  size_t n = strcspn(raw, ":");
  while (n > 0 && isspace((unsigned char) raw[n - 1]))
    n--;
  while (s < n && isspace((unsigned char) raw[s]))
    s++;
  if (n - s >= outlen)
    n = s + outlen - 1;
  memcpy(out, raw + s, n - s);
  out[n - s] = '\0';
}

/// looks up the individuals in a simple list for the haplotype_order_list
long find_in_haplotypingorderDB(char * thisname, haplotyping_orderform_fmt *individuals, long numindividuals)
{
  long i;
  char name[SMALLBUFSIZE];
  char key[SMALLBUFSIZE];
  if(thisname[0]=='\0')
    return numindividuals;

  haplotype_base_name(thisname, name, sizeof(name));
  for (i=0; i< numindividuals; i++)
    {
      haplotype_base_name(individuals[i].key, key, sizeof(key));
      if(strcmp(name, key) == 0)
	return i;
    }
  return -1;
}
/// looks up the individuals in a simple list
long find_inDB(char * thisname, long region, individualDB_fmt *individuals, long numindividuals)
{
  // individuals points to (world->)data->individuals[region]
  long i;
  char name[SMALLBUFSIZE];
  char other[SMALLBUFSIZE];

  if(thisname[0]=='\0')
    return -1;

  haplotype_base_name(thisname, name, sizeof(name));
  for (i=0; i< numindividuals; i++)
    {
      haplotype_base_name(individuals[i].name, other, sizeof(other));
      if(individuals[i].region==region && strcmp(name, other) == 0)
	return i;
    }
  return -1;
}


void print_haplotype_stat(world_fmt *world, data_fmt *data)
{
    if(world->data->haplotyping_report)
      {
	long allocbufsize = LINESIZE;
	char *buffer = (char *) mycalloc(allocbufsize,sizeof(char));
	long bufsize = 0;
//	long repmax = 0;
//	if (world->options->replicate)
//	  {
//	    if (world->options->replicatenum == 0)
//	      repmax = world->options->lchains;
//	    else
//	      repmax = world->options->replicatenum;
//	  }
//	else
//	  {
//	    repmax = 1;
//	  }
	print_haplotypes(&buffer, &allocbufsize, &bufsize, world, data);
	fprintf(world->outfile, "%s\n",buffer);
	if(world->options->progress)
	  {
	    fprintf(stdout, "%s\n",buffer);
	  }
	myfree(buffer);
      }
}


///
/// save all haplotype assignments from the worker nodes
void
get_haplotypes (world_fmt * world, option_fmt * options)
{
  (void) world;
  (void) options;
#ifdef MPI
    long maxreplicate = (options->replicate
                         && options->replicatenum >
                         0) ? options->replicatenum : 1;
    
    if (myID == MASTER && world->data->haplotyping_report)
    {
        mpi_results_master (MIGMPI_HAPLOTYPING, world, maxreplicate,
                            unpack_haplotypes_buffer);
    }
#endif
}



/// stores the individuals in a database using the name as indicator
/// all characters before : will be used to find the haplotype-inputs
/// a typical name would look like this
/// ARG34:1
/// ARG34:2
///
void store_indname(char *name, long pop, long ind, long region, data_fmt *data)
{
  char thisname[LINESIZE];
  long id;
  size_t numchar = (size_t) strcspn(name,":");
  strncpy(thisname,name,numchar);
  thisname[numchar]='\0';
  long listed = find_in_haplotypingorderDB(thisname, data->haplotyping_list, data->numhaplotyping);
  if (listed == -1)
      return;
  const char *mask = haplotyping_mask(data, listed, region);
  if (mask != NULL && mask[1] == '\0')
      return;  // '0': not haplotyped at this locus
  id = find_inDB(thisname, region, data->individuals[region], data->numindividuals[region]);
  if (id == -1)
    {
      id = data->numindividuals[region];
      data->numindividuals[region] += 1;
      data->individuals[region] = (individualDB_fmt *) myrealloc(data->individuals[region],sizeof(individualDB_fmt)* (size_t) data->numindividuals[region]);
      /* myrealloc() does not zero the new slot: the .ind NULL check read
         uninitialized memory and could write through a garbage pointer */
      memset(&data->individuals[region][id], 0, sizeof(individualDB_fmt));
      if (data->individuals[region][id].ind == NULL)
	data->individuals[region][id].ind = (long *) mycalloc(TWO,sizeof(long));
      data->individuals[region][id].id = id;
      data->individuals[region][id].ind[0] = ind;
      data->individuals[region][id].region = region;
      data->individuals[region][id].nodenum = 0;
      data->individuals[region][id].mask = mask != NULL ? strdup(mask) : NULL;
      numchar = (size_t) strcspn(name,":");
      strncpy(data->individuals[region][id].name,name,numchar);
      data->individuals[region][id].name[numchar]='\0';
#ifdef DEBUG
      printf("Added new individual to database: %li %s %li %li\n",region, data->individuals[region][id].name, id, data->numindividuals[region]);
#endif
    }
  else
    {
      data->individuals[region][id].ind[1] = ind;
#ifdef DEBUG
      printf("Found individual in database: %s %li %li\n",data->individuals[region][id].name, id, data->numindividuals[region]);
#endif
      if (data->individuals[region][id].region != region)
	warning("Region mismatch for individual %s (%li) in pop %li \n", region, name, ind, pop);
    }
}

void init_individuals(data_fmt **data, long loci)
{
  long locus;
  (*data)->individuals = (individualDB_fmt **) mycalloc(loci, sizeof(individualDB_fmt *));
  
  for(locus=0;locus<loci;locus++)
    (*data)->individuals[locus] = (individualDB_fmt *) calloc(1, sizeof(individualDB_fmt));
  (*data)->numindividuals = (long *) mycalloc(loci, sizeof(long));
}

// for multiple replication we need to reset
void reset_ID_nodelist(long locus, world_fmt * world)
{
  (void) locus;
  long i;
  for(i=0;i<world->data->numindividuals;i++)
    {
      world->data->individuals[i].nodenum = 0;
      if(world->data->individuals[i].nodep != NULL)
	memset(world->data->individuals[i].nodep,0,sizeof(node*) * (size_t) world->data->numindividuals);
    }
}

void link_individual_node(char *rawname, node *thenode, long region, world_fmt *world)
{
  worlddata_fmt *wdata = world->data;
  long subloci = world->sublocistarts[region+1] - world->sublocistarts[region];
  char thisname[LINESIZE];
  size_t numchar = (size_t) strcspn(rawname,":");
  strncpy(thisname,rawname,numchar);
  thisname[numchar]='\0';
  long id = find_inDB(thisname, region, wdata->individuals, wdata->numindividuals);
  long nnum=0;
  if(id == -1)
    {
      return;
      //      usererror("Individual with name \"%s\" (%s)\nwas not found in the haploptype states database\n[File:%s, Line: %s]\n",thisname, rawname,__FILE__,__LINE__);
    }
#ifdef DEBUG
  printf("%i> wdata->individuals[%li].nodep[]=[%s %s %c]\n",myID,id,thenode->truename,thenode->nayme,thenode->tip);
#endif
  if(wdata->individuals[id].nodep == NULL)
    wdata->individuals[id].nodep = (node **) mycalloc(2*wdata->numindividuals, sizeof(node*));
  nnum = wdata->individuals[id].nodenum;
  wdata->individuals[id].nodep[nnum] = thenode;
  wdata->individuals[id].nodenum += 1;
  if(wdata->individuals[id].nodenum==1) // first filling in of the nodenum is used to establish all arrays
    {
      if(wdata->individuals[id].difference == NULL)
	{
	  wdata->individuals[id].difference = (int *) mycalloc(subloci,sizeof(int));
	}
      else
	{
	  wdata->individuals[id].difference = (int *) myrealloc(wdata->individuals[id].difference, 
								(size_t) subloci * sizeof(int));
	  memset(wdata->individuals[id].difference,0, sizeof (int) * (size_t) subloci); 
	}
      if(wdata->individuals[id].states1==NULL)
	{
	  wdata->individuals[id].states1 = (int *) mycalloc((subloci*2),sizeof(int));
	}
      else
	{
	  wdata->individuals[id].states1 = (int *) myrealloc(wdata->individuals[id].states1, 
							     (size_t) (subloci*2) *sizeof(int));
	  memset(wdata->individuals[id].states1,0, sizeof (int) * (size_t) (2*subloci)); 
	}
      int i;
      for(i=0;i< subloci; i++)
	wdata->individuals[id].states1[i+subloci] = 1;
      
      wdata->individuals[id].total1 = 0.0;
      wdata->individuals[id].total2 = 0.0;
      wdata->individuals[id].numstates = subloci;
    }
}

/// compares haplotype fragments and establishes sameness
boolean is_same_sequence(phenotype * xx1, phenotype * xx2, long numpatterns, long numsiterates, long numstates)
{
  int i, j;
  long site;
  for(site=0; site < numpatterns; site++)
    {
      ratelike x1 = (*xx1)[site];
      ratelike x2 = (*xx2)[site];

      for(i=0;i<numsiterates;i++)
	{
	  for(j=0;j<numstates;j++)
	    {
	      if (fabs(x1[i][j] - x2[i][j])>EPSILON)
		return FALSE;
	    }
	}
    }
  return TRUE;
}

/// compares haplotype fragments and establishes sameness
boolean is_same_allele(MYREAL ** xx1, MYREAL ** xx2, long numpatterns, long numsiterates, long numstates)
{
  (void) numsiterates;
  (void) numstates;
  //int i,j;
  long site;
  for(site=0; site < numpatterns; site++)
    {
      MYREAL x1 =  (*xx1)[site] - (*xx2)[site];
      if (fabs(x1)>EPSILON)
	return FALSE;
    }
  return TRUE;
}



/// checksum to quickly spot individuals that are monomorphic
long calc_individual_checksum(int *difference, world_fmt *world, long locus)
{
  long sublocus;
  long sum=0;

  const long sublocistart = world->sublocistarts[locus];
  const long sublociend   = world->sublocistarts[locus+1];
  const long maxsubloci   = sublociend - sublocistart;
  for(sublocus=0;sublocus<maxsubloci;sublocus++)
    {
      sum +=  (long) (difference[sublocus] == 1);  // phase to resolve
    }
  return sum;
}

/// checks whether haplotype fragments are the same and marks the fragments and individuals
/// monomoprhic individuals will be then excluded using the differences
void check_individual_node(char *rawname, node *thenode, long region, world_fmt *world)
{
  (void) thenode;
  worlddata_fmt *wdata = world->data;
  long s1, s2;
  //long site;
  char thisname[LINESIZE];
  size_t numchar = (size_t) strcspn(rawname,":");
  strncpy(thisname,rawname,numchar);
  thisname[numchar]='\0';
  long id = find_inDB(thisname, region, wdata->individuals, wdata->numindividuals);
  if(id == -1)
    {
      return;
      //      usererror("Individual with name \"%s\" (%s)\nwas not found in the haploptype states database\n",thisname, rawname);
    }
  const long sublocistart = world->sublocistarts[region];
  const long sublociend   = world->sublocistarts[region+1];
  const long maxsubloci   = sublociend - sublocistart;

  for(s1=sublocistart, s2=0;s2<maxsubloci; s1++,s2++)
    {
      mutationmodel_fmt * mumod = &world->mutationmodels[s1];
      const long numpatterns = mumod->numpatterns;
      const long numsiterates = mumod->numsiterates;
      const long numstates = mumod->numstates;
      boolean decision;
      if (mumod->dataclass == SITEWORD)
	decision = !(is_same_allele(&(wdata->individuals[id].nodep[0]->x[s2].a), &(wdata->individuals[id].nodep[1]->x[s2].a), numpatterns, numsiterates,numstates));
      else
	decision = !(is_same_sequence(&(wdata->individuals[id].nodep[0]->x[s2].s), &(wdata->individuals[id].nodep[1]->x[s2].s), numpatterns, numsiterates,numstates));
      /* difference: 0 homozygous, 1 heterozygous with the phase to resolve,
	 2 heterozygous with the phase as given (#% mask '0'), never swapped
	 but part of the reported phase */
      if(decision)
	{
	  const char *mask = wdata->individuals[id].mask;
	  wdata->individuals[id].difference[s2] = (mask != NULL && mask[s2] == '0') ? 2 : 1;
	}
    }
  wdata->individuals[id].checksum = calc_individual_checksum(wdata->individuals[id].difference, world, region);
  wdata->individuals[id].anchored = 0;
  for(s2=0;s2<maxsubloci; s2++)
    if (wdata->individuals[id].difference[s2] == 2)
      wdata->individuals[id].anchored += 1;
}

/// driver to check the individuals nodes for haplotype differences
/// and removing individuals from the database that are monomorphic
void check_individual_nodes(long region, world_fmt *world)
{
  long i;
  node * thenode;
#ifdef DEBUG
  printf("%i> (Heat: %f) executing check_individual_nodes(), world->sumtips=%li\n", myID, world->heat, world->sumtips);
#endif
  for(i=0; i < world->sumtips; i++)
    {
      thenode = world->nodep[i];
#ifdef DEBUG
	  if (thenode->type != 't')
	    {
	      error("failed to show a top in ind assign for heating");
	    }
#endif 	  
      check_individual_node(thenode->truename, thenode, region, world);
    }
}

/// and removing individuals from the database that have no phase to
/// resolve: fewer than two heterozygous subloci (with one, a swap only
/// exchanges the two tips of the individual in the genealogy), counting
/// those with the phase as given (#% mask '0'), of which none is swapped
void cleanup_individual_nodes(long region, world_fmt *world)
{
  (void) region;
  int i = 0;
  long locus = world->locus;
  individualDB_fmt *ind = world->data->individuals;
  const long last = world->data->numindividuals;
  while (i < last)
    {
      if (ind[i].checksum < 1 || ind[i].checksum + ind[i].anchored < 2
	  || ind[i].numstates<2 || ind[i].targeted == 0)
	{
	  individualDB_fmt tmp = ind[i];
	  world->data->numindividuals -= 1;
	  long end = world->data->numindividuals;
	  if(i==end)
            break;
	  ind[i] = ind[end];
	  ind[end] = tmp;
	  //free(ind[end].difference);
	  //free(ind[end].states1);
	  // this will test the individual we just swapped in
#ifdef DEBUG
	  printf("%i> (Heat: %f) %s removed from total %li in region %li\n",myID, world->heat, 
		 ind[end].name, world->data->numindividuals, region);
#endif
	  i--;
	}
      i++;
      if(i>=world->data->numindividuals)
	break;
    }
  if(world->cold)
    {
      world->numhaplotypes[locus] = world->data->numindividuals;
    }
  if(world->data->numindividuals==0)
    {
      world->data->haplotyping=FALSE;
    }
  else
    {
      //world->data->individuals = (individualDB_fmt *) realloc(world->data->individuals,sizeof(individualDB_fmt)*world->data->numindividuals);
    }
}

/// frees the phase records of a chain that were not saved for the report
/// (the cold chain's records go to world->haplotypes[locus], see
/// save_haplotypes(), and its pointer is reset before the next locus)
static void free_individuals(worlddata_fmt *wdata)
{
  long id;
  for (id = 0; id < wdata->individuals_alloc; id++)
    {
      individualDB_fmt *w = &wdata->individuals[id];
      myfree(w->ind);
      if (w->nodep != NULL)
	myfree(w->nodep);
      if (w->difference != NULL)
	myfree(w->difference);
      if (w->states1 != NULL)
	myfree(w->states1);
      if (w->states2 != NULL)
	myfree(w->states2);
      if (w->hash != NULL)
	free_hash(w->hash, w->numhash, (size_t) (w->keylength > 0 ? w->keylength : w->numstates));
      /* w->mask belongs to data->individuals */
    }
  myfree(wdata->individuals);
  wdata->individuals = NULL;
  wdata->individuals_alloc = 0;
}

/// clears the phase counts of a chain at the end of burn-in: the phase
/// report shows the sampled phases only (before 7.0.113 / 6.1.89 the
/// burn-in, which starts at the input phase, was counted too)
void reset_phase_counts(world_fmt *world)
{
  long id;
  worlddata_fmt *wdata = world->data;
  if (wdata == NULL || wdata->individuals == NULL)
    return;
  for (id = 0; id < wdata->individuals_alloc; id++)
    {
      individualDB_fmt *w = &wdata->individuals[id];
      if (w->hash != NULL)
	free_hash(w->hash, w->numhash, (size_t) (w->keylength > 0 ? w->keylength : w->numstates));
      w->hash = NULL;
      w->numhash = 0;
      w->total1 = 0.0f;
      w->total2 = 0.0f;
      w->keylength = 0;
    }
}

/// copies the main haplotype structure from data to world->data: fresh
/// records for every locus. The heated chains' records of the previous
/// locus were not reset under MPI (only the cold chain's are saved and reset)
/// and were reused: an array sized for that locus's individuals, and phase
/// counts with that locus's keys, which a chain swap could carry into the
/// cold chain (heap overflow, crash, wrong phase report; fixed 2026-11-14)
void copy_individuals_from_data(data_fmt * data, worlddata_fmt * wdata, long locus)
{
  long id;
  if (wdata->individuals != NULL)
    free_individuals(wdata);
  wdata->individuals_alloc = data->numindividuals[locus];
  wdata->individuals = (individualDB_fmt *) mycalloc(MAX(1, data->numindividuals[locus]), sizeof(individualDB_fmt));
  wdata->numindividuals = data->numindividuals[locus];
  for (id=0; id < data->numindividuals[locus]; id++)
    {
      wdata->individuals[id].id = id;
      wdata->individuals[id].ind = (long *) mycalloc(TWO,sizeof(long));
      memcpy(wdata->individuals[id].ind, data->individuals[locus][id].ind, sizeof(long)*TWO);
      wdata->individuals[id].region = data->individuals[locus][id].region;
      wdata->individuals[id].nodenum = 0;
      wdata->individuals[id].mask = data->individuals[locus][id].mask; // shared, read only
      strcpy(wdata->individuals[id].name,data->individuals[locus][id].name);
    }
}


long  set_haplotype_states(individualDB_fmt *winner, char *word)
{
  if(winner->states1==NULL)
    {
      winner->states1 = (int *) calloc(strlen(word),sizeof(int));
    }
  else
    {
      winner->states1 = (int *) realloc(winner->states1,strlen(word)*sizeof(int));
    }
  long ii=0;
  while(word[ii]!='\0')
    {
      if(word[ii]=='1')
	winner->states1[ii]=1;
      else
	winner->states1[ii]=0;
      ii++;
    }
  return ii;
}

void debug_states(individualDB_fmt *w)
{
  long i;
  long sum1=0;
  long sum2=0;
  for(i=0; i<w->numstates;i++)
    {
      sum1 += w->states1[i];
      sum2 += w->states1[i+w->numstates];
    }
  if(sum1+sum2<w->numstates)
    warning("DEBUG total number of states: %li\n",sum1+sum2);
}


/// counts the current phase of an individual, one character per
/// heterozygous sublocus: the homozygous ones never change, and with them in
/// the key a phase and its complement (the same phase) were not merged
static void add_phase_counter(individualDB_fmt *w)
{
  int *het = (int *) mycalloc(w->numstates > 0 ? w->numstates : 1, sizeof(int));
  long i, k = 0;
  for (i = 0; i < w->numstates; i++)
    if (w->difference[i] != 0)
      het[k++] = w->states1[i];
  add_state_counter(&w->hash, &w->numhash, &w->total1, het, k, 1);
  w->keylength = k;
  myfree(het);
}

/// swaps the heterozygous subloci number first..last (counted among the
/// individual's heterozygous ones whose phase is resolved) between its two copies: the tip data, or
/// with record TRUE the phase record states1
static void swap_het_subloci(individualDB_fmt *w, long first, long last, boolean record)
{
  long i, k = 0;
  for (i = 0; i < w->numstates; i++)
    {
      if (w->difference[i] != 1)  // homozygous or phase as given
	continue;
      if (k >= first && k <= last)
	{
	  if (record)
	    {
	      int tmp = w->states1[i];
	      w->states1[i] = w->states1[i + w->numstates];
	      w->states1[i + w->numstates] = tmp;
	    }
	  else
	    {
	      xarray_fmt one = w->nodep[0]->x[i];
	      w->nodep[0]->x[i] = w->nodep[1]->x[i];
	      w->nodep[1]->x[i] = one;
	    }
	}
      k++;
    }
}

/// test switches (environment, read once): MIGRATE_HAP_NOSWEEP,
/// MIGRATE_HAP_NOPREFIX turn the new moves off, MIGRATE_HAP_CHECK compares
/// the sweep's likelihood with a full recomputation
static int hap_env(int which)
{
  static int v[3] = {-1, -1, -1};
  static const char *names[3] = {"MIGRATE_HAP_NOSWEEP", "MIGRATE_HAP_NOPREFIX", "MIGRATE_HAP_CHECK"};
  if (v[which] < 0)
    v[which] = getenv(names[which]) != NULL;
  return v[which];
}

/// internal nodes (top nodelets) on the way from node p to the root, bottom up
static long hap_collect_path(node *p, node **path, long n)
{
  node *q;
  while (p != NULL)
    {
      switch (p->type)
	{
	case 't':
	  p = p->back;
	  break;
	case 'm':
	case 'd':
	  q = showtop(p);
	  p = q->back;
	  break;
	case 'i':
	  q = showtop(p);
	  path[n++] = q;
	  p = q->back;
	  break;
	default:   /* 'r' */
	  return n;
	}
    }
  return n;
}

/// log likelihood of sublocus xs after recomputing it along path[0..n-1]
static MYREAL hap_sublocus_like(world_fmt *world, long xs, node **path, long n)
{
  const long locus = world->locus;
  const long sublocus = world->sublocistarts[locus] + xs;
  mutationmodel_fmt *s = &world->mutationmodels[sublocus];
  long i;
  for (i = 0; i < n; i++)
    (*nuview[xs]) (s, sublocus, xs, path[i], world, locus);
  return treelike_seq(s, xs, world, locus);
}

/// phase sweep: one Metropolis flip per heterozygous sublocus of individual
/// w, in order, genealogy fixed. Given the genealogy the subloci are
/// independent, so each flip changes only its own sublocus, recomputed along
/// the two tips' paths to the root (cost of the whole sweep about one path
/// update of all subloci). Returns FALSE when the fast path does not apply
/// (not sequence data, BEAGLE, UEP).
static boolean sweep_haplotypes(world_fmt *world, individualDB_fmt *w)
{
#ifdef BEAGLE
  (void) world; (void) w;
  return FALSE;
#else
  const long locus = world->locus;
  const long sublocistart = world->sublocistarts[locus];
  long i, n;
  static node **path = NULL;
  static long pathsize = 0;
#ifdef UEP
  if (world->options->uep)
    return FALSE;
#endif
  for (i = 0; i < w->numstates; i++)
    if (w->difference[i] == 1 && world->mutationmodels[sublocistart + i].datatype != 's')
      return FALSE;
  if (pathsize < 2 * world->sumtips + 2)
    {
      pathsize = 2 * world->sumtips + 2;
      path = (node **) myrealloc(path, (size_t) pathsize * sizeof(node *));
    }
  n = hap_collect_path(w->nodep[0], path, 0);
  n = hap_collect_path(w->nodep[1], path, n);   /* shared part redone after both tips */
  const MYREAL heat = world->options->heating ? world->heat : 1.0;
  for (i = 0; i < w->numstates; i++)
    {
      if (w->difference[i] != 1)  // homozygous or phase as given
	continue;
      const MYREAL oldlike = treelike_seq(&world->mutationmodels[sublocistart + i], i, world, locus);
      xarray_fmt one = w->nodep[0]->x[i];
      w->nodep[0]->x[i] = w->nodep[1]->x[i];
      w->nodep[1]->x[i] = one;
      const MYREAL newlike = hap_sublocus_like(world, i, path, n);
      if (world->options->prioralone || oldlike < newlike
	  || LOG(RANDUM()) < (newlike - oldlike) * heat)
	{
	  int tmp = w->states1[i];
	  w->states1[i] = w->states1[i + w->numstates];
	  w->states1[i + w->numstates] = tmp;
	}
      else
	{
	  one = w->nodep[0]->x[i];
	  w->nodep[0]->x[i] = w->nodep[1]->x[i];
	  w->nodep[1]->x[i] = one;
	  (void) hap_sublocus_like(world, i, path, n);
	}
    }
  /* total from the root (only its top node is recomputed): no drift */
  world->likelihood[world->G] = treelikelihood(world);
  if (hap_env(2))
    {
      const MYREAL fast = world->likelihood[world->G];
      set_tree_down_dirty (w->nodep[0]);
      set_tree_down_dirty (w->nodep[1]);
      smooth (world->root->next, crawlback (world->root->next), world, locus);
      const MYREAL full = treelikelihood(world);
      static long checked = 0;
      if (fabs(full - fast) > 1e-6 * (1.0 + fabs(full)))
	fprintf(stderr, "MIGRATE_HAP_CHECK: sweep %.10f full %.10f\n", fast, full);
      if (++checked % 1000 == 0)
	fprintf(stderr, "MIGRATE_HAP_CHECK: %ld sweeps checked\n", checked);
    }
  return TRUE;
#endif
}

/// update haplotypes. Half of the moves sweep all heterozygous subloci of
/// one individual (sweep_haplotypes). The others swap one heterozygous
/// sublocus between the two copies or, in half of them when it has more than
/// two, a block of them: from a random one onward, or up to it (the same
/// pair of haplotypes with the copies on the other tips). Single swaps had to
/// pass through poorly fitting recombinant haplotypes, and individuals with
/// many heterozygous subloci stayed in one phase. All proposals are their own
/// inverse and are chosen independently of the state, so the acceptance is
/// the likelihood ratio.
long swap_haplotypes(world_fmt *world)
{
  long locus = world->locus;
  long first, last;
  const long sublociend   = world->sublocistarts[locus+1]-world->sublocistarts[locus];
  if (sublociend==1)
    return -1L; // no swapping of haplotype needed
  /* no individual of this locus has two heterozygous subloci
     (cleanup_individual_nodes() removed them all) */
  if (!world->data->haplotyping || world->data->numindividuals < 1)
    return -1L;
  long winnerid = RANDINT(0,world->data->numindividuals-1);
  individualDB_fmt *winner = &(world->data->individuals[winnerid]);
  const long nhet = winner->checksum;
#ifdef DEBUG
  debug_states(winner);
#endif
  if (!hap_env(0) && RANDUM() < 0.5
      && sweep_haplotypes(world, winner))
    {
      if(world->data->haplotyping_report)
	add_phase_counter(winner);
      return -1L;
    }
  if (nhet > 2 && RANDUM() < 0.5)
    {
      const long k = RANDINT(1, nhet-1);
      if (hap_env(1) || RANDUM() < 0.5)
	{
	  first = k;
	  last = nhet-1;
	}
      else
	{
	  first = 0;
	  last = k-1;
	}
    }
  else
    {
      first = last = RANDINT(0, nhet-1);
    }
  swap_het_subloci(winner, first, last, FALSE);
  // accept or reject move
  MYREAL oldlike = world->likelihood[world->G];
  set_tree_down_dirty (winner->nodep[0]);      
  set_tree_down_dirty (winner->nodep[1]);
  smooth (world->root->next, crawlback (world->root->next), world, locus);
  MYREAL newlike = treelikelihood(world);
  if (newlike==0.0)
    error("likelihood zeroed");
  /* power posterior: the data likelihood is heated (fixed 2026-10-01);
     without data (NODATA=YES) every phase is equally likely, as in the
     other moves (the data likelihood was used here) */
  if (world->options->prioralone || oldlike < newlike
      || LOG(RANDUM()) < (newlike - oldlike) * (world->options->heating ? world->heat : 1.0))
    {
      world->likelihood[world->G] = newlike;
#ifdef MIGRATE_VERIFY_BEAGLE_ACCEPTED_TREE_CACHE
      verify_beagle_haplotype_cache(world);
#endif
      swap_het_subloci(winner, first, last, TRUE);
    }
  else
    {
      swap_het_subloci(winner, first, last, FALSE);
      set_tree_down_dirty (winner->nodep[0]);      
      set_tree_down_dirty (winner->nodep[1]);
      smooth (world->root->next, crawlback (world->root->next), world, locus);
      newlike = treelikelihood(world);
    }
  if(world->data->haplotyping_report)
    add_phase_counter(winner);
  return -1L;
}
  
void free_haplotypes(world_fmt *world, long locus)
{
  individualDB_fmt *ii = world->haplotypes[locus];
  if(ii->difference!=NULL)
    myfree(ii->difference);
  if(ii->states1!=NULL)
    myfree(ii->states1);
  if(ii->states2!=NULL)  
    myfree(ii->states2);
  free_hash(ii->hash,ii->numhash,(size_t) (ii->keylength > 0 ? ii->keylength : ii->numstates));
  ii = NULL;
}

/// the posterior mode of the phase of an individual at a locus (the state
/// with the largest count after merging each state with its complement,
/// written starting with 0, as in the report); NULL when nothing was
/// recorded. *prob is its posterior probability.
static char *phase_mode(individualDB_fmt *ii, double *prob)
{
  const long keylen = ii->keylength;
  char **showkeys;
  int *showvalues;
  char *best = NULL;
  long leaves = 0, z = 0, i;
  double bestvalue = -1.0, total = 0.0;
  *prob = 0.0;
  if (ii->total1 == 0.0f || keylen <= 0 || ii->hash == NULL)
    return NULL;
  hash_leaves(ii->hash, ii->numhash, &leaves);
  if (leaves == 0)
    return NULL;
  charvec2d(&showkeys, leaves, keylen + 1);
  showvalues = (int *) mycalloc(leaves, sizeof(int));
  show_hash(ii->hash, ii->numhash, (size_t) keylen, &showkeys, &showvalues, &z);
  best = (char *) mycalloc(keylen + 1, sizeof(char));
  for (i = 0; i < z; i++)
    {
      if (showkeys[i][0] == '\0')
	continue;
      char key[keylen + 1];
      memcpy(key, showkeys[i], (size_t) keylen);
      key[keylen] = '\0';
      const double value = (double) extract_showkeys(showkeys, showvalues, (int) z, (int) keylen, (int) i);
      if (key[0] == '1')
	{
	  long k;
	  for (k = 0; k < keylen; k++)
	    key[k] = (key[k] == '0') ? '1' : '0';
	}
      total += value;
      if (value > bestvalue)
	{
	  bestvalue = value;
	  memcpy(best, key, (size_t) keylen + 1);
	}
    }
  free_charvec2d(showkeys);
  myfree(showvalues);
  *prob = total > 0.0 ? bestvalue / total : 0.0;
  return best;
}

/// a site state for comparing the two copies of an individual: missing data
/// in any spelling is the same
static char phase_site_state(char c)
{
  c = (char) toupper((unsigned char) c);
  return strchr("N?-OX", c) != NULL ? '?' : c;
}

/* phased-infile: the phased sequences and the comments, filled locus by
   locus (serial runs free the sequences of a locus after running it) */
static struct
{
  boolean checked, usable;
  char ***seq;          /* [pop][ind]: all sites of all subloci */
  long *offset;         /* first site of each sublocus in seq */
  long **partner;       /* [pop][ind]: the other copy of the individual, -1 */
  char *comments;
  long commentsize, alloccomments;
} phased;

static boolean phased_infile_usable(world_fmt *world, data_fmt *data, option_fmt *options)
{
  long pop, locus, s, ind, i;
  char name[SMALLBUFSIZE], other[SMALLBUFSIZE];
  if (phased.checked)
    return phased.usable;
  phased.checked = TRUE;
  phased.usable = FALSE;
  if (!options->phasedinfile || !options->haplotyping || world->haplotypes == NULL)
    return FALSE;
  if (data->oldsyntax || strchr(DNASEQUENCETYPES, options->datatype) == NULL)
    {
      warning("phased-infile: only DNA sequence data in the new infile syntax can be written; no %s\n",
	      options->phasedinfilename);
      return FALSE;
    }
  for (s = 0; s < data->allsubloci; s++)
    if (world->mutationmodels[s].dataclass != SITECHARACTER)
      {
	warning("phased-infile: sublocus %li is not a sequence; no %s\n", s + 1, options->phasedinfilename);
	return FALSE;
      }
  for (pop = 0; pop < data->numpop; pop++)
    for (locus = 1; locus < data->loci; locus++)
      if (data->numind[pop][locus] != data->numind[pop][0])
	{
	  warning("phased-infile: the loci of population %li have different individuals; no %s\n",
		  pop + 1, options->phasedinfilename);
	  return FALSE;
	}
  phased.offset = (long *) mycalloc(data->allsubloci + 1, sizeof(long));
  for (s = 0; s < data->allsubloci; s++)
    phased.offset[s + 1] = phased.offset[s] + world->mutationmodels[s].numsites;
  phased.seq = (char ***) mycalloc(data->numpop, sizeof(char **));
  phased.partner = (long **) mycalloc(data->numpop, sizeof(long *));
  for (pop = 0; pop < data->numpop; pop++)
    {
      const long n = data->numind[pop][0];
      phased.seq[pop] = (char **) mycalloc(MAX(1, n), sizeof(char *));
      phased.partner[pop] = (long *) mycalloc(MAX(1, n), sizeof(long));
      for (ind = 0; ind < n; ind++)
	{
	  phased.seq[pop][ind] = (char *) mycalloc(phased.offset[data->allsubloci] + 1, sizeof(char));
	  phased.partner[pop][ind] = -1;
	  haplotype_base_name(data->indnames[pop][ind][0], name, sizeof(name));
	  for (i = 0; i < n && phased.partner[pop][ind] == -1; i++)
	    {
	      if (i == ind)
		continue;
	      haplotype_base_name(data->indnames[pop][i][0], other, sizeof(other));
	      if (strcmp(name, other) == 0)
		phased.partner[pop][ind] = i;
	    }
	}
    }
  phased.alloccomments = LINESIZE;
  phased.comments = (char *) mycalloc(phased.alloccomments, sizeof(char));
  phased.usable = TRUE;
  return TRUE;
}

/// phased-infile: the posterior mode of the phase of every haplotyped
/// individual at this locus; copies the sequences of the locus, with the two
/// copies swapped at every heterozygous sublocus whose mode state is 1.
/// Needs the sequences of the locus (serial: before free_datapart(); MPI:
/// the master keeps them) and the phase counts of the locus (saved at the end
/// of run_locus(), or received from the workers).
void phase_locus_for_infile(world_fmt *world, data_fmt *data, option_fmt *options, long locus)
{
  long pop, ind, s, i;
  char name[SMALLBUFSIZE];
  if (!phased_infile_usable(world, data, options))
    return;
  const long sstart = world->sublocistarts[locus];
  const long send = world->sublocistarts[locus + 1];
  for (pop = 0; pop < data->numpop; pop++)
    {
      const long n = data->numind[pop][0];
      boolean *swap = (boolean *) mycalloc(MAX(1, n * (send - sstart)), sizeof(boolean));
      for (ind = 0; ind < n; ind++)
	{
	  const long j = phased.partner[pop][ind];
	  long id, nhet = 0;
	  long *het;
	  double prob;
	  char *key;
	  if (j <= ind) /* no partner, or the pair was done at its first copy */
	    continue;
	  haplotype_base_name(data->indnames[pop][ind][0], name, sizeof(name));
	  id = find_inDB(data->indnames[pop][ind][0], locus, world->haplotypes[locus], world->numhaplotypes[locus]);
	  if (id == -1)
	    continue;
	  key = phase_mode(&world->haplotypes[locus][id], &prob);
	  if (key == NULL)
	    continue;
	  het = (long *) mycalloc(send - sstart + 1, sizeof(long));
	  for (s = sstart; s < send; s++)
	    {
	      const long numsites = world->mutationmodels[s].numsites;
	      long site;
	      for (site = 0; site < numsites; site++)
		if (phase_site_state(data->yy[pop][ind][s][0][site][0])
		    != phase_site_state(data->yy[pop][j][s][0][site][0]))
		  break;
	      if (site < numsites)
		het[nhet++] = s;
	    }
	  if (phased.alloccomments - phased.commentsize < LINESIZE)
	    {
	      phased.alloccomments += 10 * LINESIZE;
	      phased.comments = (char *) myrealloc(phased.comments, (size_t) phased.alloccomments * sizeof(char));
	    }
	  if (nhet != (long) strlen(key))
	    phased.commentsize += mysnprintf(phased.comments + phased.commentsize, LINESIZE,
					     "# %s locus %li: phase left as in the input (%li heterozygous subloci, %li in the report)\n",
					     name, locus + 1, nhet, (long) strlen(key));
	  else
	    {
	      for (i = 0; i < nhet; i++)
		if (key[i] == '1')
		  {
		    swap[ind * (send - sstart) + het[i] - sstart] = TRUE;
		    swap[j * (send - sstart) + het[i] - sstart] = TRUE;
		  }
	      phased.commentsize += mysnprintf(phased.comments + phased.commentsize, LINESIZE,
					       "# %s locus %li: mode %s probability %.3f\n",
					       name, locus + 1, key, prob);
	    }
	  myfree(het);
	  myfree(key);
	}
      for (ind = 0; ind < n; ind++)
	for (s = sstart; s < send; s++)
	  {
	    const long src = (swap[ind * (send - sstart) + s - sstart] && phased.partner[pop][ind] != -1)
	      ? phased.partner[pop][ind] : ind;
	    const long numsites = world->mutationmodels[s].numsites;
	    long site;
	    for (site = 0; site < numsites; site++)
	      phased.seq[pop][ind][phased.offset[s] + site] = data->yy[pop][src][s][0][site][0];
	  }
      myfree(swap);
    }
}

/// phased-infile=YES:name -- writes the infile with the posterior mode of
/// the phase of every haplotyped individual and locus (see
/// phase_locus_for_infile()); the mode is taken for each individual and locus
/// on its own, not as the best joint configuration, and its probability is
/// written as a comment. Master only, after the phase report. With fromdata
/// the loci are phased here (MPI: the master keeps all sequences).
void write_phased_infile(world_fmt *world, data_fmt *data, option_fmt *options, boolean fromdata)
{
  const long numpop = data->numpop;
  const long loci = data->loci;
  long pop, ind, locus, s, i;
  FILE *f;
  if (fromdata)
    for (locus = 0; locus < loci; locus++)
      phase_locus_for_infile(world, data, options, locus);
  if (!phased_infile_usable(world, data, options))
    return;
  f = fopen(options->phasedinfilename, "w");
  if (f == NULL)
    {
      warning("phased-infile: cannot write %s\n", options->phasedinfilename);
      return;
    }
  fprintf(f, "%li %li %s\n", numpop, data->allsubloci, options->title);
  for (locus = 0; locus < loci; locus++)
    {
      fprintf(f, "%s(", locus > 0 ? " " : "");
      for (s = world->sublocistarts[locus]; s < world->sublocistarts[locus + 1]; s++)
	fprintf(f, "%ss%li", s > world->sublocistarts[locus] ? " " : "", world->mutationmodels[s].numsites);
      fprintf(f, ")");
    }
  fprintf(f, "\n# phased by migrate-n %s (phased-infile): the posterior mode of the phase of each\n", MIGRATEVERSION);
  fprintf(f, "# individual and locus taken on its own; mode = one character per heterozygous\n");
  fprintf(f, "# sublocus, 1 = the copies were swapped there (relative to %s)\n", options->infilename);
  fprintf(f, "%s", phased.comments);
  for (i = 0; i < data->numhaplotyping; i++)
    {
      boolean any = FALSE;
      fprintf(f, "#%% %s:", data->haplotyping_list[i].key);
      for (locus = 0; locus < loci; locus++)
	if (data->haplotyping_list[i].pick != NULL && data->haplotyping_list[i].pick[locus] != NULL)
	  any = TRUE;
      if (any)
	for (locus = 0; locus < loci; locus++)
	  fprintf(f, " %s", data->haplotyping_list[i].pick[locus] != NULL ? data->haplotyping_list[i].pick[locus] : "*");
      fprintf(f, "\n");
    }
  for (pop = 0; pop < numpop; pop++)
    {
      fprintf(f, "%li %s\n", data->numind[pop][0], data->popnames[pop]);
      for (ind = 0; ind < data->numind[pop][0]; ind++)
	{
	  char label[SMALLBUFSIZE];
	  size_t len;
	  mysnprintf(label, SMALLBUFSIZE, "%s", data->indnames[pop][ind][0]);
	  len = strlen(label);
	  while (len > 0 && isspace((unsigned char) label[len - 1]))
	    label[--len] = '\0';
	  fprintf(f, "%-*s", (int) options->nmlength, label);
	  for (s = 0; s < data->allsubloci; s++)
	    fprintf(f, "%s%.*s", s > 0 ? " " : "", (int) (phased.offset[s + 1] - phased.offset[s]),
		    phased.seq[pop][ind] + phased.offset[s]);
	  fputc('\n', f);
	}
    }
  fclose(f);
  for (pop = 0; pop < numpop; pop++)
    {
      for (ind = 0; ind < data->numind[pop][0]; ind++)
	myfree(phased.seq[pop][ind]);
      myfree(phased.seq[pop]);
      myfree(phased.partner[pop]);
    }
  myfree(phased.seq);
  myfree(phased.partner);
  myfree(phased.offset);
  myfree(phased.comments);
  phased.usable = FALSE;
}
