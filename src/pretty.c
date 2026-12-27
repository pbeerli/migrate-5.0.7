/*
 *  pretty.c
 *  migrate-n
 *
 *  Created by Peter Beerli on 7/25/05.
 *  changed to accomodate libharu (libhpdf) 2.4 August 2023
 *  Copyright 2005-2023 Peter Beerli. All rights reserved.
 
 Permission is hereby granted, free of charge, to any person obtaining
 a copy of this software and associated documentation files (the
 "Software"), to deal in the Software without restriction, including
 without limitation the rights to use, copy, modify, merge, publish,
 distribute, sublicense, and/or sell copies of the Software, and to
 permit persons to whom the Software is furnished to do so, subject
 to the following conditions:
 
 The above copyright notice and this permission notice shall be
 included in all copies or substantial portions of the Software.
 
 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
 MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
 IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR
 ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF
 CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
 WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
 
 *
 */
//#ifdef PRETTY
#pragma clang diagnostic ignored "-Wformat-nonliteral"
#include "skyparam.h"
#include "pretty.h"
#include "joint_combine.h"
#include "convergence.h"
#include "data.h"
#include "options.h"
#include "migevents.h"
#include "mutationmodel.h"
#include "menu.h"
#include "priors.h"
#include "bayes.h"
#include "speciate.h"
#include "world.h"
#include "reporter.h"
#include <hpdf.h>
#include "pretty_ua.h"
#include "pdf_fonts_embedded.h"
#ifdef BEAGLE
#include "beagle.h"
#endif
#include <stdarg.h>
#include <assert.h>
#define LINESTRETCH 15
//#define NOT_PERCENTILES FALSE
//#define PERCENTILES TRUE
#define SQUARE 0
#define DIAMOND 1

#ifndef A4PAPER
#define LETTERADJUST 50
#else
#define LETTERADJUST 0
#endif

//#ifndef HAS_INDIX
#define INDIX(a,b,c) ((a)*(b)+(c))
//#define HAS_INDIX
//#endif
extern int myID;	  /*!< myID=0 for single-cpu program and master in MPI program, worker nodes myID > 0 */
extern time_t startseconds;
HPDF_Doc doc;
HPDF_Page page;
//HPDF_Page canvas; // new it seems that page and canvas are the same
HPDF_Font helv;
HPDF_Font helvob;
HPDF_Font symb;
HPDF_Font cour;
int page_counter;
char pdf_pagetitle[LINESIZE+1];
char pdf_time[LINESIZE+1];
#define ALLELEDATA_FONTSIZE 8.0 /* allelic data listing */
/* TRUE while a table header is repeated on a continuation page: the repeat
   is pagination decoration (an artifact), not a second header row */
static boolean ua_repeat_header = FALSE;
double page_height;
double left_margin;
extern int numcpu;
static HPDF_Page firstpage;
double timestampy;
void pdf_printf_right(double x, double y, char string[],...);
int pdf_print_header(char *title);
void pdf_print_contents_at(double x, double y, char *title);
void pdf_draw_line(double xs, double ys, double xe, double ye);
void pdf_migrate_logo(double x, double y, double stretch);
void pdf_migrate_logo_lines(double x, double y, double stretch);
void pdf_print_time(double startx, double *pageheight, char text[]);
boolean  pdf_advance(double *page_height);
void pdf_print_seqdata (double margin, world_fmt * world, data_fmt * data, option_fmt * options);
void pdf_print_seqdata_note (world_fmt * world, data_fmt * data);
void pdf_printf_next(double x, double *y, char string[], ...);
void pdf_printf_ralign(double rx, double y, char string[], ...);
void pdf_printf(double x, double y, char align, char string[], ...);
void pdf_print_tableline(double *width, char *fmt, ...);
void pdf_print_result_param (double *lx,  MYREAL *param, long numpop, long pop,
                             boolean usem);
void pdf_table(int cols, int rows, char **buffer, char *position, int col_overflow, double separator);

long nice_element(MYREAL param, char *element, MYREAL lower, MYREAL mid, MYREAL upper,
                  int low_mid_digits, int mid_upper_digits, char delimiter);
void pdf_linedotplot(long n, double *x, double *y, double dotcolor[], double linecolor[], MYREAL linethickness, double width, double height, boolean has_dots, boolean has_line);

void pdf_print_symbol(double lx, int fontsize, char pos, char *symbolstring);

void pdf_print_citation(char type[],world_fmt *world);
void pdf_print_section_title(double *page_width, double * page_height, char *title);
double pdf_print_line_element(double lx, double ly, double offset, char *title);
double pdf_print_line_element2(double lx, double ly, double offset, double value, int fmt1, int fmt2);
void symbol_Theta(double lx, double ly, int size, long subscript);
void symbol_Growth(double lx, double ly, int size, long subscript);
void symbol_mlf(double lx, double ly, int size, long subscript);
double quantiler(double *values, double prob1, double prob2, long range1, long range2);
void symbol_R(double lx, double ly, int size, long subscript);
void symbol_M(double lx, double ly, int size, long subscript1, long subscript2, boolean usem);
void symbol_D(double lx, double ly, int size, long subscript1, long subscript2);
void symbol_S(double lx, double ly, int size, long subscript1, long subscript2);
void symbol_Hexp(double lx, double ly, int size);
void draw_rect(HPDF_Page page, double x, double y, const char* label);
double pdf_page_advance_or_not(double *mypage_height, double need_pixels);
boolean pdf_advance_half(double *mypage_height);
void   pdf_draw_tick(double xs, double ys, int orientation, double ticklength, double value, int digits);
double prettytick(double mi, double ma, long ticks,
                 double *nmi, double *nma, double * newdelta, int * digits);
void  pdf_create_axes(int up, double xmin, double xmax, long ticks, double lx, double ly, double length);
void pdf_print_dot(double xs, double ys, double width, int shape, double color[]);
void findmoments(double *vals, long n, double *p01, long *pos01, double *p99, long *pos99, double *mm, long *posmm);
void findoutliers(double *vals, long n,
                  double *p01, long *pos01,
                  double *p99, long *pos99,
                  double *mm, long *posmm);
void findminmax_freq_only(double *vals, long n, double *p00, long *pos00, double *p100, long *pos100);
void pdf_print_line_species(char *title, double lx, double ly, double offset, long frompop, long topop);
void  pdf_print_line_mig(char *migtitle, double lx, double page_height, double offset, long frompop, long topop);
void pdf_print_bayestableheader(double mypage_height, double left_margin, double right_margin, double *offset);
void pdf_print_line_theta(double lx, double ly, double offset, long j);
void pdf_print_line_growth(double lx, double ly, double offset, long j);
void pdf_print_line_mlf(double lx, double ly, double offset, long j);
void pdf_print_line_rate(double lx, double ly, double offset, long j, long exponent);
void pdf_fill_stroke(double x1, double y1, double x2, double y2, double x3, double y3, double x4, double y4);
void pdf_title(char *title, double page_width);
void find_posterior_min_max(double *minval, double *maxval, long start, long stop, bayes_fmt *bayes, long locus);
void pdf_pretty_histogram(long pa, long rpa,long numbins, double * results, long stride, char * set50,
                          char * set95, long * bins, double delta, MYREAL * mini, MYREAL * maxi,
                          double lx, double ly, world_fmt *world, double themin, double themax);
void pdf_advance_hist(long numpop, long *z, double *lx, double *ly);
void pdf_putc(double *x, double *y, double leftborder, double rightborder, char message);
void pdf_printf_cell(double *x, double *y, double width, char string[], ...);
void    pdf_print_connection_table (world_fmt * world, option_fmt *options, data_fmt * data);
void    pdf_print_connection_table (world_fmt * world, option_fmt *options, data_fmt * data);
void pdf_printf_right_next(double x, double *y, char string[],...);
void    pdf_print_distance_table (world_fmt * world, option_fmt * options, data_fmt * data);
void pdf_print_ratetbl (world_fmt * world, option_fmt * options, long locus, char header);
void pdf_print_param_order(world_fmt *world);
int count_elements(char *fmt);
void pdf_print_allelelegend(double *column_width, long loci);
void pdf_print_dataheader (boolean first, char *title, double *column_width, long pop, world_fmt * world,
			   option_fmt * options, data_fmt * data);
void pdf_print_alleledata (double margin, world_fmt * world, data_fmt * data, option_fmt * options);
void pdf_print_sequence(double right_margin, data_fmt *data, long locus, long pop, long ind);
void format_helper(MYREAL * matrix, long len, int *fmt1, int *fmt2);
void pdf_print_matrix_line(long whichline, double width, long cols,long rows,MYREAL * matrix,boolean ismig);
void pdf_print_result_header (double *lx, char *titletext, world_fmt * world);
void pdf_print_popstring(double *lx, long pop, world_fmt *world, option_fmt *options, data_fmt *data);
void pdf_print_replicate(double lx, world_fmt *world, long maxrep, long rep, long locus);
void pdf_print_result_population (double *lx, long pop, world_fmt * world,
				  option_fmt * options, data_fmt * data);
void pdf_print_comment(double lx, double *ly, char *this_text);
void    pdf_print_correlation_table (world_fmt * world, option_fmt * options, data_fmt * data);
void method_set(double lx, char method);
void pdf_table_footnote(double lx, long failed, boolean percentiles);
void  translate_buffer_table(long cols, long rows, char **thebuffer, char **header, char ***elements);
void  extract_column_buffer_table(long col, long cols, long rows, char **thebuffer, double *x);
void  find_col_width(int cols, int rows, char ***elements, char **header, double *col_widths);
double align_column(char position, double cw, double col_leftmargin);
void  define_col_start(double cols, double * col_widths, int col_overflow, char *position, double page_width, double separator, double *col_starts);
void  pdf_print_table_header(char * position, int cols, double *col_starts,char **header);
void pdf_print_symbol_no(char value, char* symbolstring, double lx, char pos);
long pdf_table2(int cols, int rows, char **header, char **header2, char ***elements, char *position, int col_overflow, double separator);
void pdf_print_endline(void);
void findminmax(double *vals, const long n, double *min, double *max);
//##errorhandler

#include <setjmp.h>

static jmp_buf env;

#ifdef HPDF_DLL
void  __stdcall
#else
void
#endif
error_handler (HPDF_STATUS   error_no,
               HPDF_STATUS   detail_no,
               void         *user_data)  __attribute__((noreturn));

#ifdef HPDF_DLL
void  __stdcall
#else
void
#endif
error_handler (HPDF_STATUS   error_no,
               HPDF_STATUS   detail_no,
               void         *user_data)
{
  (void) user_data;
  printf ("ERROR: error_no=%04X, detail_no=%u\n", (HPDF_UINT)error_no,
	  (HPDF_UINT)detail_no);
  longjmp(env, 1);
}

///
/// returns the quantile at prob1 or prob2, if the value at prob2 is smaller than
/// the value at prob1 then the value at prob1 is return otherwise the value at prob2.
/// We assume range1< range2
double quantiler(double *values, double prob1, double prob2, long range1, long range2)
{
    double *temp;
    MYREAL a,b;
    if (range2==0)
        return 0.0;
    temp = (double *) mycalloc((range2+1),sizeof(double));
    memcpy(temp, values,sizeof(double)*(size_t) range2);
    qsort ((void *) temp, (size_t) range2, sizeof (double), doublecmp);
    a = temp[((long) (range1 * prob1))];
    b = temp[((long) ((range2-1) * prob2))];
    myfree(temp);
    return (double) (a<b ? b : a);
}

void symbol_Theta(double lx, double ly, int size, long subscript)
{
    char *thetatitle = "\xce\x98"; /* U+0398 THETA (symb is a Unicode font) */
    char tempstring[STRSIZE];
    int subsize =  (int) (0.75 * size);
    double lxdelta = lx + (double) 0.8 * size;
    double lydelta = ly - (double) 0.5 * subsize;
    if(subscript >= 0)
        mysnprintf(tempstring,STRSIZE,"%li",subscript);
    else
        mysnprintf(tempstring,STRSIZE," ");
    HPDF_Page_SetFontAndSize (page, symb, (float) size);
    pdf_print_contents_at(lx,ly,thetatitle);
    HPDF_Page_SetFontAndSize (page, symb, (float) subsize);
    pdf_print_contents_at(lxdelta,lydelta,tempstring);
    // backt to default
    HPDF_Page_SetFontAndSize (page, helv, 10);
}

void symbol_Growth(double lx, double ly, int size, long subscript)
{
    char *growthtitle = "g";
    char tempstring[STRSIZE];
    int subsize =  (int) (0.75 * size);
    double lxdelta = lx + (double) 0.8 * size;
    double lydelta = ly - (double) 0.5 * subsize;
    if(subscript >= 0)
        mysnprintf(tempstring,STRSIZE,"%li",subscript);
    else
        mysnprintf(tempstring,STRSIZE," ");
    HPDF_Page_SetFontAndSize (page, helv, (float) size);
    pdf_print_contents_at(lx,ly,growthtitle);
    HPDF_Page_SetFontAndSize (page, symb, (float) subsize);
    pdf_print_contents_at(lxdelta,lydelta,tempstring);
    // backt to default
    HPDF_Page_SetFontAndSize (page, helv, 10);
}
/* a prior bound for the PDF prior table: five characters as before
   (0.010, 1.446, 10.00), small values as 1.0e-05 (the full-precision
   9.999999747e-06 ran into the next columns) */
static char *pdf_prior_number(char *tmp, double x)
{
  if (x != 0.0 && fabs (x) < 1e-3)
    mysnprintf (tmp, LINESIZE, "%.1e", x);
  else
    {
      char t[LINESIZE];
      mysnprintf (t, LINESIZE, "%f", x);
      mysnprintf (tmp, LINESIZE, "%.5s", t);
    }
  return tmp;
}

void symbol_mlf(double lx, double ly, int size, long subscript)
{
    char *growthtitle = "\xce\xb1"; /* U+03B1 alpha (symb is a Unicode font) */
    char tempstring[STRSIZE];
    int subsize =  (int) (0.75 * size);
    double lxdelta = lx + (double) 0.8 * size;
    double lydelta = ly - (double) 0.5 * subsize;
    if(subscript >= 0)
        mysnprintf(tempstring,STRSIZE,"%li",subscript);
    else
        mysnprintf(tempstring,STRSIZE," ");
    HPDF_Page_SetFontAndSize (page, symb, (float) size);
    pdf_print_contents_at(lx,ly,growthtitle);
    HPDF_Page_SetFontAndSize (page, symb, (float) subsize);
    pdf_print_contents_at(lxdelta,lydelta,tempstring);
    // backt to default
    HPDF_Page_SetFontAndSize (page, helv, 10);
}

void symbol_R(double lx, double ly, int size, long subscript)
{
    char *thetatitle = "\xce\xbc"; /* U+03BC mu (symb is a Unicode font) */
    char tempstring[STRSIZE];
    //int subsize =  (int) (0.75 * size);
    //double lxdelta = lx + (double) 0.8 * size;
    //double lydelta = ly - (double) 0.5 * subsize;
    if(subscript > -1)
        mysnprintf(tempstring,STRSIZE,"%li",subscript);
    else
    {
        if(subscript < -1)
            mysnprintf(tempstring,STRSIZE,"combined");
        else
            mysnprintf(tempstring,STRSIZE," ");
    }
    HPDF_Page_SetFontAndSize (page, symb, (float) size);
    pdf_print_contents_at(lx,ly,thetatitle);

    HPDF_Page_SetFontAndSize (page, symb, 10.0);
    mysnprintf(tempstring,STRSIZE,"[10");
    pdf_print_contents_at(lx+13,ly,tempstring); //print the scale should look like this [x10-5]
    HPDF_Page_SetFontAndSize (page, symb, 8.0);
    mysnprintf(tempstring,STRSIZE,"%li",subscript);
    pdf_print_contents_at(lx+26,ly+4,tempstring); // print the exponent as superscript
    HPDF_Page_SetFontAndSize (page, symb, 10.0);
    mysnprintf(tempstring,STRSIZE,"]");
    pdf_print_contents_at(lx+35,ly,tempstring);


    //    if(subscript < -1)
    //    HPDF_Page_SetFontAndSize (page, helv, subsize);
    //else
    //    HPDF_Page_SetFontAndSize (page, symb, subsize);
    //pdf_print_contents_at(lxdelta,lydelta,tempstring);
    // backt to default
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

void symbol_M(double lx, double ly, int size, long subscript1, long subscript2, boolean usem)
{
    char *migt1 = "M";
    char *migt2 = "xNm";
    char *migtitle = usem ? migt1 : migt2;
    int msub = usem ?  size/2 : size+ size/2;
    char tempstring[STRSIZE];
    int subsize =  (int) (0.75 * size);
    double lxdelta = lx + (double) 0.8 * size + msub;
    double lydelta = ly - (double) 0.5 * subsize;
    mysnprintf(tempstring,STRSIZE,"%li->%li",subscript1,subscript2);
    HPDF_Page_SetFontAndSize (page, helv, (float) size);
    pdf_print_contents_at(lx,ly,migtitle);
    HPDF_Page_SetFontAndSize (page, symb, (float) subsize);
    pdf_print_contents_at(lxdelta,lydelta,tempstring);
    // backt to default
    HPDF_Page_SetFontAndSize (page, helv, 10);
}

void symbol_D(double lx, double ly, int size, long subscript1, long subscript2)
{
    char *migtitle ="\xce\x94"; /* U+0394 Delta (symb is a Unicode font) */
    int msub = size/2;
    char tempstring[STRSIZE];
    int subsize =  (int) (0.75 * size);
    double lxdelta = lx + (double) 0.8 * size + msub;
    double lydelta = ly - (double) 0.5 * subsize;
    mysnprintf(tempstring,STRSIZE,"%li->%li",subscript1,subscript2);
    HPDF_Page_SetFontAndSize (page, symb, size);
    pdf_print_contents_at(lx,ly,migtitle);
    HPDF_Page_SetFontAndSize (page, symb, subsize);
    pdf_print_contents_at(lxdelta,lydelta,tempstring);
    // backt to default
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

void symbol_S(double lx, double ly, int size, long subscript1, long subscript2)
{
    char *migtitle ="\xcf\x83"; /* U+03C3 sigma (symb is a Unicode font) */
    int msub = size/2;
    char tempstring[STRSIZE];
    int subsize =  (int) (0.75 * size);
    double lxdelta = lx + (double) 0.8 * size + msub;
    double lydelta = ly - (double) 0.5 * subsize;
    mysnprintf(tempstring,STRSIZE,"%li->%li",subscript1,subscript2);
    HPDF_Page_SetFontAndSize (page, symb, (float) size);
    pdf_print_contents_at(lx,ly,migtitle);
    HPDF_Page_SetFontAndSize (page, symb, (float) subsize);
    pdf_print_contents_at(lxdelta,lydelta,tempstring);
    // backt to default
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

void symbol_Hexp(double lx, double ly, int size)
{
    char *title = "H";
    char tempstring[STRSIZE];
    int subsize =  (int) (0.75 * size);
    double lxdelta = lx + (double) 0.8 * size;
    double lydelta = ly - (double) 0.5 * subsize;
    mysnprintf(tempstring,STRSIZE,"exp");
    HPDF_Page_SetFontAndSize (page, helv, (float) size);
    pdf_print_contents_at(lx,ly,title);
    HPDF_Page_SetFontAndSize (page, helv, (float) subsize);
    pdf_print_contents_at(lxdelta,lydelta,tempstring);
    // backt to default
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

///
/// Draw a simple line from x0,y0 to x0/y0, this function does not change
/// thickness or line type
void pdf_draw_line(double xs, double ys, double xe, double ye)
{
  HPDF_Page_MoveTo(page, (float) xs, (float) ys);
  HPDF_Page_LineTo(page, (float) xe, (float) ye);
    HPDF_Page_Stroke(page);
}

///
/// draw a rectangle [from haru examples]
void draw_rect(HPDF_Page mypage, double x, double y, const char* label)
{
    HPDF_Page_SetFontAndSize (mypage, helv, 10.0);
    HPDF_Page_BeginText(mypage);
    HPDF_Page_TextOut(mypage, (float) x, (float) (y - 10.), label);
    HPDF_Page_EndText(mypage);
    
    HPDF_Page_Rectangle(mypage, (float) x, (float) (y - 40.), 220., 25.);
}

///
/// when there are fewer than need_pixels create a new page and
/// and push page_height down so that the need_pixel object will fit.
double pdf_page_advance_or_not(double *mypage_height, double need_pixels)
{
    boolean new_page = FALSE;
    if(*mypage_height < need_pixels)
    {
        pdf_new_page("");
        *mypage_height = (double) (HPDF_Page_GetHeight(page));
        *mypage_height -= 55. + LINESTRETCH;
        new_page = TRUE;
    }
    return new_page;
}

///
/// advance a line and check whether we are at the end of the page, if yes then add a new page
boolean pdf_advance(double *mypage_height)
{
    *mypage_height -= LINESTRETCH;
    return (boolean) (pdf_page_advance_or_not(mypage_height, 55.));
}
///
/// advance a half-line and check whether we are at the end of the page, if yes then add a new page
boolean pdf_advance_half(double *mypage_height)
{
    *mypage_height -= LINESTRETCH/2.;
    return (boolean) (pdf_page_advance_or_not(mypage_height, 55.));
}

#define HORIZONTAL 0
#define VERTICAL   1
///
/// plot a single tick with label at location x/y.
// \param xs  x coordinate in true paper coordinates (points)
// \param xy  y coordinate in true paper coordinates (points)
/// \param orientation either HORIZONTAL or VERTICAL, on HORIZONTAL=0 is checked
/// \param ticklength length of a the tick to draw
/// \param value this is a double value to put into the label
/// \param digits number of decimal digits
void   pdf_draw_tick(double xs, double ys, int orientation, double ticklength, double value, int digits)
{
    double w;
    double h;
    double tl = ticklength;
    char *title;
    title = (char *) mycalloc(100,sizeof(char));
    mysnprintf(title,LINESIZE,"%.*f",digits, value);
    w = (double) HPDF_Page_TextWidth(page, title);
    h = (double) HPDF_Page_GetCurrentFontSize(page);
    if(orientation==HORIZONTAL)
    {
        pdf_print_contents_at(xs-w/2, ys-tl-h, title);
        pdf_draw_line(xs,ys, xs , ys - tl);
    }
    else
    {
        pdf_print_contents_at(xs-tl-w-2, ys-h/2+2, title);
        pdf_draw_line(xs,ys, xs-tl , ys);
    }
    myfree(title);
}

///
/// find pretty values for tick labels
/// using heuristics
double prettytick(double mi, double ma, long ticks,
                 double *nmi, double *nma, double * newdelta, int * digits)
{
  (void) nma;
    double newvalue = 0;
    double dist = (ma - mi)/ticks;
    double multiplier[6];
    long  lmi = (long) (floor(log10(dist)));
    double scale  = (double) pow(10.,lmi);
    long i=0;
    multiplier[0] = 1.;
    multiplier[1] = 2.;
    multiplier[2] = 2.5;
    multiplier[3] = 5.;
    multiplier[4] = 10.;
    multiplier[5] = 20.;
    if(lmi<3)
      *digits = (int) labs(lmi);
    else
        *digits = 0;
    dist /= scale;
    if(dist < 1.)
        dist *= 10.;
    else
        dist /= 10.;
    if(dist >= 10.)
        dist /= 10.;
    else
        dist *= 10.;
    i = 0;
    while(i < 5 && dist > multiplier[i])
    {
        i++;
    }
    *newdelta = scale * multiplier[i];
    *nmi = (double) ceil(mi/(*newdelta) - 0.05) * (*newdelta);
    
    return newvalue;
}

///
/// horizontal axis for log10 coordinates: ticks at whole decades labelled
/// with the parameter values (0.001, 0.01, ...), every other decade when
/// the range spans more than six
static boolean pdf_hist_logaxis = FALSE;

static void pdf_create_log_axis(double lmin, double lmax, double lx, double ly, double length)
{
  long k;
  const long k0 = (long) ceil(lmin - 0.02), k1 = (long) floor(lmax + 0.02);   /* the axis may end a bin short of a decade */
  const long step = (k1 - k0 > 6) ? 2 : 1;
  pdf_draw_line(lx, ly, lx + length, ly);
  if (lmax <= lmin)
    return;
  if (lmax - lmin <= 3.0)
    {   /* a short range: also 2 and 5 times each decade */
      static const double mult[3] = {1.0, 2.0, 5.0};
      for (k = (long) floor(lmin) ; k <= k1; k++)
        {
          long m;
          for (m = 0; m < 3; m++)
            {
              const double lv = (double) k + log10(mult[m]);
              if (lv < lmin - 0.02 || lv > lmax + 0.02)
                continue;
              pdf_draw_tick(lx + (lv - lmin) / (lmax - lmin) * length, ly, HORIZONTAL, 3,
                            mult[m] * pow(10.0, (double) k), k < 0 ? (int) -k : 0);
            }
        }
      return;
    }
  for (k = k0; k <= k1; k += step)
    pdf_draw_tick(lx + ((double) k - lmin) / (lmax - lmin) * length, ly, HORIZONTAL, 3,
                  pow(10.0, (double) k), k < 0 ? (int) -k : 0);
}

///
/// create a vertical or horizontal axis
/// \param up is either HORIZONTAL=1 or VERTICAL
/// \param xmin  real start value
/// \param xmax  real end value
/// \param ticks number of ticks
/// \param lx    x paper coordinate to start axis
/// \param ly    y paper coordinate to start axis
/// \param length  length on paper in paper coordinate system
void  pdf_create_axes(int up, double xmin, double xmax, long ticks, double lx, double ly, double length)
{
    long i;
    int digits = 3;
    double value = 0.0;
    double plotdelta = length/ticks;
    double realdelta;
    double newxmin;
    double newxmax;
    double newrealdelta;
    double newlx;
    double newly;
    // pretty printing of labels
    // find pretty tickmarks
    if (fabs(xmin-xmax)<DBL_EPSILON)
    {
        if (xmin!=0.0)
        {
            xmax=xmin + 0.1*xmin;
        }
        else
        {
            xmax = 0.1;
        }
    }
    realdelta = (xmax - xmin)/ticks;
    prettytick(xmin,xmax, ticks, &newxmin, &newxmax, &newrealdelta,&digits);
    //
    if(up!=HORIZONTAL)
    {
        //xcode newlx = lx;
        newly = ly + (newxmin-xmin)/(xmax-xmin) * length;
        plotdelta *= newrealdelta/realdelta;
        pdf_draw_line(lx,ly, lx ,ly + length);
        for(i=0; i<ticks; i++)
        {
            value = newxmin+i*newrealdelta;
            if(value>xmax)
                break;
            pdf_draw_tick(lx, newly+i*plotdelta, VERTICAL, 3, value, digits);
        }
    }
    else
    {
        pdf_draw_line(lx,ly, lx + length, ly);
        newly = ly;
        newlx = lx + (newxmin-xmin)/(xmax-xmin) * length;;
        plotdelta *= newrealdelta/realdelta;
        
        for(i=0; i<ticks; i++)
        {
            value = newxmin+i*newrealdelta;
            if(value>xmax)
                break;
            pdf_draw_tick(newlx + i*plotdelta,
                          newly, HORIZONTAL, 3, value, digits);
        }
    }
}

///
/// plot a dot of the shape i (currently i = square or diamond) at position
/// xs and ys in RGB color is a double vector of 3 values
void pdf_print_dot(double xs, double ys, double width, int shape, double color[])
{
  float x = (float) xs;
  float y = (float) ys; 
  float w = (float) (width / 2.);
  float red = (float) color[0];
  float green = (float) color[1];
  float blue = (float) color[2];
  HPDF_Page_SetRGBFill(page, red, green, blue);
  switch(shape)
    {
    case SQUARE:
      HPDF_Page_MoveTo(page, x-w, y-w);
      HPDF_Page_LineTo(page, x+w, y-w);
      HPDF_Page_LineTo(page, x+w, y+w);
      HPDF_Page_LineTo(page, x-w, y+w);
      HPDF_Page_LineTo(page, x-w, y-w);
      break;
    case DIAMOND:
    default:
            HPDF_Page_MoveTo(page, x, y + w);
            HPDF_Page_LineTo(page, x+w, y);
            HPDF_Page_LineTo(page, x, y-w);
            HPDF_Page_LineTo(page, x-w, y);
            HPDF_Page_LineTo(page, x, y + w);
            break;
    }
    HPDF_Page_Fill(page);
    HPDF_Page_SetRGBFill(page, 0, 0, 0);
}

void findmoments(double *vals, long n, double *p01, long *pos01, double *p99, long *pos99, double *mm, long *posmm)
{
    long i;
    double val;
    double total = 0.;
    *mm = - (double) (LONG_MAX);
    *p01 = 0.;
    *p99 = 0.;
    *pos01 = 0;
    *pos99 = 0;
    *posmm = 0;
    for(i=0;i<n; i++)
    {
        val = (double) vals[i];
        total += val;
        if( *mm < val)
        {
            *mm = val;
            *posmm = i;
        }
    }
    val = 0.;
    for(i=0;i<n; i++)
    {
        val += (double) vals[i]/total;
        //printf("findmoments:val:: %li %f %f %f\n",i,val,vals[i],total);
        if(val < 0.01)
        {
            //	    if(*p01  < (double) vals[i])
            //  {
            *p01 = (double) vals[i];
            *pos01 = i;
            //  }
        }
        if(val <= 0.99)
        {
            //	    if(*p99 < (double) vals[i])
            //  {
            *p99 = (double) vals[i];
            *pos99 = i;
            //   }
        }
    }
}

///
/// finds outliers in vals and retunrs some specified quantiles and the position of these
/// values in the vals vector.
void findoutliers(double *vals, long n,
                  double *p01, long *pos01,
                  double *p99, long *pos99,
                  double *mm, long *posmm)
{
    long i;
    double * temp;
    if(n==0)
    {
        warning("findoutliers(): The number of values to check for the histogram is zero\n");
        return;
    }
    temp = (double *) mycalloc((n+1),sizeof(double));
    memcpy(temp,vals,(size_t)n*sizeof(double));
    qsort(temp, (size_t) n, sizeof(double), doublecmp);
    
    *mm = (double) temp[n-1];
    *p01 = (double) temp[(long)(n * 0.01)];
    *p99 = (double)temp[(long)(n * 0.99)];
    *pos01 = 0;
    *pos99 = 0;
    *posmm = 0;
    for(i=0;i<n; i++)
    {
        if(vals[i] <= *p01)
        {
            *pos01 = i;
        }
        if(vals[i] < *p99)
        {
            *pos99 = i;
        }
        
        if(vals[i] < *mm)
        {
            *posmm = i;
        }
        
    }
    myfree(temp);
}

///
/// only for fractions 0..1
void findminmax_freq_only(double *vals, long n, double *p00, long *pos00, double *p100, long *pos100)
{
    long i;
    double val;
    double total = 0.;
    *p00 = 0.;
    *p100 = 0.;
    *pos00 = 0;
    *pos100 = 0;
    for(i=0;i<n; i++)
    {
        val = (double) vals[i];
        total += val;
    }
    val = 0.;
    for(i=0;i<n; i++)
    {
        val += (double) vals[i]/total;
        if(val < 0.000001)
        {
            *p00 = (double) vals[i];
            *pos00 = i;
        }
        if(val < 0.999999)
        {
            *p100 = (double) vals[i];
            *pos100 = i;
        }
    }
}

///
/// create a histogram from bincounts at a specific location and width and height
/// If binmax is -9999 then the maximum is reset to the 99% percentile.
/// If binmax is -999 then the maximum is reset to the 100% percentile
/// if nofreq is TRUE then the y axes is treated literally and not scaled
void pdf_histogram(double *binvals, char *set50, char *set95, long bins, double bindelta, double binmin, double binmax, double lx, double ly, double width, double height, boolean nofreq, MYREAL *priors)
{
    long i;
    //double total=0.0;
    double binvalsmax=0.0;
    //double priorsmax=0.0f;
    long binvalspos;
    double p99=0.0;
    long pos99=0;
    double p100=0.0;
    long pos100=0;
    double p00=0.0;
    long pos00=0;
    double p01=0.0;
    long pos01=0;
    double x = 0.;
    double delta = width / bins;
    long numbins = bins;
    
    double red[3]={0.99,0.,0.};
    //double sumval=0.0;
    //double sumprior=0.0;
#ifdef DEBUG
    //    double ss1=0.0;
    //    double ss2=0.0;
#endif 
    if(nofreq)
    {
        findoutliers(binvals,bins,&p01,&pos01, &p99,
                     &pos99, &binvalsmax, &binvalspos);
    }
    else
        findmoments(binvals,bins,&p01,&pos01, &p99,
                    &pos99, &binvalsmax, &binvalspos);
    //fprintf(stdout,"@#@#@ p01=%f, pos01=%li, p99=%f, pos99=%li, binvalsmax=%f, binvalspos=%li\n",p01,pos01, p99,
    //	    pos99, binvalsmax, binvalspos);
    //total = 0.;
    //if(priors == NULL)
    //{
    //    for(i=0;i<bins;i++)
    //    {
    //        total += (double) binvals[i];
    //    }
    //}
//    else
//    {
//        priorsmax=-HUGE;
//        for(i=0;i<bins;i++)
//        {
//            if (priors[i]>priorsmax)
//                priorsmax = priors[i];
//            total += (double) binvals[i];
//        }
//        priorsmax = priorsmax/binvalsmax;
//    }
    if(binmax < -9000)
    {
        binmax = binmin + pos99 * bindelta;
        delta = width/pos99;
        numbins = pos99;
    }
    else
    {
        if(binmax < -900)
        {
            findminmax_freq_only(binvals,bins,&p00,&pos00, &p100,
                                 &pos100);
            binmax = binmin + pos100 * bindelta;
            delta = width/pos100;
            numbins = pos100;
        }
    }
    if(nofreq)
    {
        if (p99==0.0)
            p99=binmax;
        pdf_create_axes(VERTICAL, 0.0, p99, 5, lx, ly, height);
    }
    else
        pdf_create_axes(VERTICAL, 0, binvalsmax/*(total)**@#@#@#@***/, 5, lx, ly, height);
    if (pdf_hist_logaxis)
      pdf_create_log_axis(binmin, binmax, lx, ly, width);
    else
      pdf_create_axes(HORIZONTAL, binmin , binmax, 5, lx, ly, width);
    HPDF_Page_SetLineWidth(page, (float) delta);
    
    x = (double) (delta/2.0);
    for(i=0;i<numbins;i++)
    {
        if(set50[i] == '1')
            HPDF_Page_SetRGBStroke(page, 0.1f, 0.1f, 0.1f);
        else
        {
            if(set95[i] == '1')
                HPDF_Page_SetRGBStroke(page, 0.4f, 0.4f, 0.4f);
            else
                HPDF_Page_SetRGBStroke(page, 0.8f, 0.8f, 0.8f);
        }
        if(nofreq)
        {
            if(binvals[i]/p99 > 1.0)
            {
                pdf_draw_line(lx+x,ly+0,lx+x,ly + height);
                pdf_print_dot(lx+x, ly + height - 3.0, 3, SQUARE, red);
            }
            else
                pdf_draw_line(lx+x,ly+0,lx+x,ly + binvals[i]/p99 * height);
        }
        else
            pdf_draw_line(lx+x,ly+0,lx+x,ly + binvals[i]/binvalsmax * height);
#ifdef DEBUG
	//fprintf(stderr,"stderr> %li: %f histheight=%f val=%f / %f\n",i, lx+x,ly+ binvals[i]/binvalsmax * height, binvals[i],binvalsmax);       
	//fprintf(stderr,"stderr> %li: %f histheight=%f val=%f / %f\n",i, lx+x,ly+ binvals[i]/binvalsmax * height, binvals[i],binvalsmax);
#endif
        if(priors !=NULL)
        {
	  if (priors[i]/binvalsmax < 1.0)
            pdf_print_dot(lx+x, ly + (((double) priors[i]/binvalsmax) * height) , 1, SQUARE, red);
        }
        x += delta;
    }
    //printf ("###########>>>>>>>> %f %f\n", sumval, sumprior);
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    HPDF_Page_SetLineWidth(page, 1);
}

///
/// create a histogram from bincounts at a specific location and width and height using *std as +-std dev
/// If binmax is -9999 then the maximum y-value printed is reset to the 99% percentile.
/// If binmax is -999 then the maximum y-value printed is reset to the 100% percentile
/// if nofreq is TRUE then the y axes is treated literally and are not scaled
/// world is needed for the skyline plots so that we can plot the dots for
/// the data points onto the graph.
void pdf_histogram_plus(double *binvals, MYREAL *std,
                        char *set50, char *set95,
                        long bins, double bindelta, double binmin, double binmax,
                        double lx, double ly, double width, double height,
                        MYREAL valmax, boolean nofreq, world_fmt * world, double * confidence, long topop)
{
    long locus;
    long ind;
    long pop;
    double ratio;
    double xcoord;
    double averagerate=0.;
    long i;
    //long nbmin;
    double total=0.0;
    double binvalsmax=0.0;
    long binvalspos;
    double p99=0.0;
    long pos99= -1;
    double p100=0.0;
    long pos100= -1;
    double p00=0.0;
    long pos00= -1;
    double p01=0.0;
    long pos01= -1;
    double x = 0.0;
    double delta = width / bins;
    long numbins = bins;
    //long grouping = 0;
    float r;
    double vold=0.;
    double xold;
    double *upper;
    double *lower;
    MYREAL l;
    MYREAL v;
    MYREAL u;
    //    long k;
    double blue[3]={0.0,0.0,0.99};
    double red[3]={0.99,0.0,0.0};
    
    upper = (double*) mycalloc(numbins,sizeof(double));
    lower = (double*) mycalloc(numbins,sizeof(double));
    // setting lower and upper to the mean values;
    memcpy(upper, binvals, (size_t) numbins * sizeof(double));
    memcpy(lower, binvals, (size_t) numbins * sizeof(double));
    
    for(i=0; i< numbins; i++)
    {
        upper[i] += fabs(std[i]);
        lower[i] -= fabs(std[i]);
        if(lower[i] < 0.0)
            lower[i] = 0.0;
    }
    if(nofreq)
    {
        findoutliers(binvals,bins,&p01,&pos01, &p99,
                     &pos99, &binvalsmax, &binvalspos);
    }
    else
        findmoments(upper,bins,&p01,&pos01, &p99,
                    &pos99, &binvalsmax, &binvalspos);
    // fprintf(stdout,"p01=%f, pos01=%li, p99=%f, pos99=%li, binvalsmax=%f, binvalspos=%li\n",p01,pos01, p99,
    //	    pos99, binvalsmax, binvalspos);
    total = 0.;
    for(i=0;i<bins;i++)
    {
        total += (double) upper[i];
    }
    
    if(binmax < -9000)
    {
        //find the 99% percentile of the upper limit to show the whole skyline
        //the closeup should not use this setting because it may be dominated by
        //few spikes
        findoutliers(upper,bins,&p01,&pos01, &p99,
                     &pos99, &binvalsmax, &binvalspos);
        if (pos99 <= 0)
        {
            binmax = binmin;
            delta=0.0;
            numbins = 0;
        }
        else
        {
            binmax = binmin + pos99 * bindelta;
            delta = width/pos99;
            numbins = pos99;
        }
    }
    else
    {
        if(binmax < -900)
        {
            findminmax_freq_only(upper,bins,&p00,&pos00, &p100,
                                 &pos100);
            if(pos100 <=0 )
            {
                binmax=binmin;
                delta=0.0;
                numbins=0;
            }
            else
            {
                binmax = binmin + pos100 * bindelta;
                delta = width/pos100;
                numbins = pos100;
            }
        }
    }
    if(valmax < binvalsmax)
    {
      binvalsmax = (double) valmax;
    }
    if(nofreq)
    {
        //	if(p99 > 5000.)
        //  p99 = 5000.;
        if(binvalsmax < p99)
            p99 = binvalsmax;
        
        pdf_create_axes(VERTICAL, 0, p99, 5, lx, ly, height);
    }
    else
    {
        pdf_create_axes(VERTICAL, 0, binvalsmax/total, 5, lx, ly, height);
    }
    pdf_create_axes(HORIZONTAL, binmin , binmax, 6, lx, ly, width);
    if(world->options->has_datefile)
    {
        ratio = width / (binmax - binmin);
        for(locus = 0; locus < world->loci; locus++)
        {
            if(world->bayes->mu)
                averagerate += world->options->meanmu[locus] * world->bayes->histogram[locus].modes[world->numpop2+world->locus];
            else
                averagerate += world->options->meanmu[locus];
        }
        averagerate /= world->loci;
        pop = topop;
        //	for(pop=0; pop < world->numpop; pop++)
        //  {
        /* a caller that could not work out which population this plot
           belongs to passes -1; never index numind/sampledates with it */
        if(pop >= 0 && pop < world->numpop && world->data->numind != NULL)
        {
            for(ind = 0; ind < world->data->numind[pop][0]; ind++)
            {
	      xcoord = (double) (world->data->sampledates[pop][0][ind].date
				* world->options->generation_year
				* averagerate);
	      pdf_print_dot(lx+(xcoord * ratio), ly-3.0, 3.0, DIAMOND, blue);
            }
        }
	    //  }
    }
    
    
    //    x = delta/1.95;
    x = delta/2.0;
    
    xold = x;
    if(nofreq)
    {
      //nbmin = (long) MAX(2.,((double) numbins)/50.);//I need a better algorithm! MAX(2.,((double) numbins)/200.);
        //bayes_smooth(lower,numbins,nbmin, TRUE,FALSE);
        //bayes_smooth(binvals,numbins, nbmin, TRUE,FALSE);
        //bayes_smooth(upper,numbins, nbmin, TRUE,FALSE);
        warning("\nNO SMOOTHING for plotting!\n");
        vold = binvals[0];
    }
    for(i=0;i<numbins;i++)
    {
        if(set50[i] == '1')
            HPDF_Page_SetRGBStroke(page, 0.1f, 0.1f, 0.1f);
        else
        {
            if(set95[i] == '1')
                HPDF_Page_SetRGBStroke(page, 0.4f, 0.4f, 0.4f);
            else
                HPDF_Page_SetRGBStroke(page, 0.8f, 0.8f, 0.8f);
        }
        if(nofreq)
        {
            l = lower[i];
            u = upper[i];
            v = binvals[i];
            if(confidence !=NULL && confidence[i]>=1.0)
            {
                xold = x;
                vold = (double) v;
                x += delta;
                continue;
            }
            HPDF_Page_SetLineWidth(page, (float) delta);
            if(u/p99 > 1.0)
            {
                if(l/p99 < (1.0 + SMALLEPSILON))
                {
                    pdf_draw_line(lx+x,ly + ((double) l)/p99 * height,
                                  lx+x,ly + height);
                }
                pdf_print_dot(lx+x, ly + height, 3, SQUARE, red);
            }
            else
            {
                pdf_draw_line(lx+x,ly + ((double) l)/p99 * height,
                              lx+x,ly + ((double) u)/p99 * height);
            }
            HPDF_Page_SetRGBStroke(page, 0.2f, 0.2f, 0.2f);
            
            if(((double) v)/p99 < (1.0 + SMALLEPSILON))
            {
                //                pdf_draw_line(lx+x,ly + ((double) v)/p99 * height-1.0F,
                //              lx+x,ly + ((double) v)/p99 * height+1.0F);
                HPDF_Page_SetLineWidth(page, 1.0);
                pdf_draw_line(lx+xold,ly + ((double) vold)/p99 * height,
                              lx+x,ly + ((double) v)/p99 * height);
                vold  = (double) v;
                xold = x;
            }
            else
            {
                if(vold<p99)
                {
                    HPDF_Page_SetLineWidth(page, 1.0);
                    pdf_draw_line(lx+xold,ly + ((double) vold)/p99 * height,
                                  lx+x,ly + height);
                }
                vold  = p99;
                xold = x;
            }
        }
        else
        {
            HPDF_Page_SetRGBStroke(page, 0.8f, 0.8f, 0.8f);
            HPDF_Page_SetLineWidth(page, (float) delta);
            pdf_draw_line(lx+x,ly+0,lx+x,ly + ((double) binvals[i])/binvalsmax * height);
            HPDF_Page_SetLineWidth(page, (float) (delta/3.));
            HPDF_Page_SetRGBStroke(page, 0.5f, 0.5f, 0.5f);
            pdf_draw_line(lx+x,ly+((double) binvals[i])/binvalsmax * height,
                          lx+x,ly + ((double) upper[i])/binvalsmax * height);
            pdf_draw_line(lx+x,ly+((double) lower[i])/binvalsmax * height,
                          lx+x,ly + ((double) binvals[i])/binvalsmax * height);
        }
        //fprintf(stderr,"%f %f %f\n",lx+x,ly+ binvals[i]/binvalsmax * height, binvals[i]);
        if(confidence != NULL)
        {
	  r = (float) confidence[i];
	  if(r>1.0f && r < 0.0f)
	    continue;
	  HPDF_Page_SetLineWidth(page, (float) delta);
	  HPDF_Page_SetRGBStroke(page, r,r,r);
	  pdf_draw_line(lx+x,ly + height+5.0,
			lx+x,ly + height+10.0);
            //	    pdf_print_dot(lx+x, ly + height + 5, 3, SQUARE, red);
        }
        x += delta;
    }
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    HPDF_Page_SetLineWidth(page, 1);
    myfree(lower);
    myfree(upper);
}

void pdf_master_init(world_fmt *world, option_fmt *options, data_fmt *data)
{
    ////////////////////////////////////
    pdf_init();
    /* PDF/UA-1 tagging: starts the tagging context and sets the
       document-level metadata (/Lang, /DisplayDocTitle, /Metadata,
       /Title); the drawing below stays untagged until a function is
       instrumented with pretty_ua_push()/begin_content() */
    pretty_ua_start_document(doc, options->title);
    // add first page
    pdf_new_page(options->title);
    pdf_master_title(options->title);//, &left_margin);
    pdf_print_options(world, options, data);
	pdf_print_data_summary(world, options, data,  &page_height, &left_margin);
	if (options->verbose)
	  {
	    pdf_print_data (world, options, data);
	    if(options->murates_fromdata)
	      pdf_print_mutationrate_weights(options->mu_rates, options->segregs, options->wattersons, world->loci);
	  }
    ////////////////////////////////////
}


int pdf_init(void)
{
  //pdf_type1_fontdef font1_def;
  //pdf_type1_fontdef font2_def;
  //pdf_type1_fontdef font3_def;
  //pdf_type1_fontdef font4_def;
    
  /* Create a new PDF document. */
  //  doc = pdf_doc_new();
  //pdf_doc_new_doc(doc);
  get_time (pdf_time, "%H:%M:%S"); /* page footers, from the first page on */
  doc = HPDF_New (error_handler, NULL);
  if (!doc) {
    printf ("error: cannot create PdfDoc object\n");
    return 1;
  }
  
  //  if (setjmp(env)) {
  //  HPDF_Free (doc);
  //  return 1;
  //}
  /* helv/helvob/cour are embedded (real font programs, Liberation Sans/
     Sans Italic/Mono -- metric-compatible with Helvetica/Helvetica-Oblique/
     Courier by design, so this preserves the existing layout) so they
     satisfy PDF/UA-1's font-embedding requirement (ISO 14289-1:2014
     7.21.4.1); their ToUnicode mapping was already implicit and correct via
     WinAnsiEncoding, so embedding is all that was needed here.

     symb used to be the Standard-14 Symbol font, with the symbol_*()
     functions drawing plain ASCII letters ('Q', 'a', 'm', 'D', 's', ...)
     that only *looked* like Greek/math glyphs because Symbol's own
     built-in encoding remaps them -- the PDF itself stored the literal
     ASCII byte, with no Unicode meaning attached anywhere, and Symbol is
     itself un-embeddable (another Standard-14 font). Both problems
     (7.21.4.1 font-embedding and 7.21.7 glyph-to-Unicode) are fixed the
     same way: symb is now a *second* HPDF_Font handle onto the same
     already-embedded Liberation Sans font program (no new font/license
     entry needed -- verified via fontTools that Liberation Sans already
     covers every Greek/math glyph symbol_*() uses), obtained via
     libharu's built-in UTF-8/CID support (HPDF_UseUTFEncodings() +
     HPDF_GetFont(..., "UTF-8"), confirmed by reading hpdf_doc.c/
     hpdf_font_cid.c: a TrueType fontdef with a double-byte encoder gets
     built as a real Type0/CID font, with libharu generating a correct
     ToUnicode CMap from the actual UTF-8 text drawn). symbol_*()'s own
     content was updated in tandem to draw the real Unicode character
     (e.g. U+0398 GREEK CAPITAL LETTER THETA) instead of the old
     Symbol-remapped ASCII placeholder -- see each function's own
     comment. */
  {
    const char *helv_name = HPDF_LoadTTFontFromMemory (doc, pdf_font_helv_ttf, pdf_font_helv_ttf_len, HPDF_TRUE);
    const char *helvob_name = HPDF_LoadTTFontFromMemory (doc, pdf_font_helvob_ttf, pdf_font_helvob_ttf_len, HPDF_TRUE);
    const char *cour_name = HPDF_LoadTTFontFromMemory (doc, pdf_font_cour_ttf, pdf_font_cour_ttf_len, HPDF_TRUE);
    if (!helv_name || !helvob_name || !cour_name)
    {
        printf ("error: failed to load an embedded font\n");
        return 1;
    }
    helv   = HPDF_GetFont (doc, helv_name, "WinAnsiEncoding");
    helvob = HPDF_GetFont (doc, helvob_name, "WinAnsiEncoding");
    cour   = HPDF_GetFont (doc, cour_name, "WinAnsiEncoding");
    if (HPDF_UseUTFEncodings (doc) != HPDF_OK)
    {
        printf ("error: HPDF_UseUTFEncodings failed\n");
        return 1;
    }
    symb = HPDF_GetFont (doc, helv_name, "UTF-8");
  }
  if (!symb)
  {
      printf ("error: failed to create the Unicode symbol font\n");
      return 1;
  }
    /* Add Helvetica Font. */
  //   font1_def = pdf_create_type1_fontdef(PDF_FONT_HELVETICA);
  //pdf_doc_add_type1font(doc, font1_def, NULL, NULL);
  /* Add Helvetica-Oblique Font. */
  //font2_def = pdf_create_type1_fontdef(PDF_FONT_HELVETICA_OBLIQUE);
  //pdf_doc_add_type1font(doc, font2_def, NULL, NULL);
  /* Add Symbol Font. */
  //font3_def = pdf_create_type1_fontdef(PDF_FONT_SYMBOL);
  //pdf_doc_add_type1font(doc, font3_def, NULL, NULL);
  /* Add Courier Font. */
  //font4_def = pdf_create_type1_fontdef(PDF_FONT_COURIRE);
  //pdf_doc_add_type1font(doc, font4_def, NULL, NULL);
  return 0;
}

///
/// generate a new PDF page with a border rectangle and with page numbers and
/// title in top right corner and impressum at bottom left
int pdf_new_page(char *title)
{
    char stemp[LINESIZE];
    HPDF_Page old_page = page;
    if(strlen(title)>1)
        strncpy(pdf_pagetitle,title,80);
    /* Add a page to the document. */
    page = HPDF_AddPage(doc);
    HPDF_Page_SetSize (page, HPDF_PAGE_SIZE_LETTER, HPDF_PAGE_PORTRAIT);
    page_counter += 1;
    /* Get the page object of the page. */
    //page = pdf_page_get_page(page);
    /* close whatever tagged span is open on the old page (a section that
       overflows onto a new page); reopened below after this page's own
       border/header/footer artifact */
    pretty_ua_suspend_for_new_page(old_page);

    /*Set current font to "Helvetica" and set the size to 10. */
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    
    HPDF_Page_SetLineWidth(page, 1);
    /* draw page rectangle 50pt from border: decoration, a PDF/UA artifact,
       like the running header and the impressum below */
    pretty_ua_begin_artifact(page);
    HPDF_Page_Rectangle(page, 50, 50,
                           HPDF_Page_GetWidth(page) - 100,
                           HPDF_Page_GetHeight(page) - 110);
    HPDF_Page_Stroke(page);
    /* print the title of the analysis*/
    pdf_print_header(pdf_pagetitle);
    /* print the impressum at the bottome*/
    mysnprintf(stemp,LINESIZE,"Migrate %s: (http://popgen.sc.fsu.edu) [program run on %s]",MIGRATEVERSION, pdf_time);
    HPDF_Page_SetFontAndSize (page, helv, 6.0);
    pdf_print_contents_at(50, 42, stemp);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    pretty_ua_end_artifact(page);
    pretty_ua_resume_after_new_page(page);
    return 0;
}



void pdf_print_mutationrate_weights(MYREAL *murates, long *segregs, MYREAL *wattersons, long loci)
{
    double offset[]={55.,150.,280.,380.};
    double page_width;
    //double page_height;
    left_margin=55.0;
    char title[]="Relative mutation rate among loci estimated from the data";
    long locus;
    //long row;
    //long rows = loci+2;
    //long cols = 4;
    double lx = left_margin;
    double ly;
    char st[STRSIZE];
    double mumean=0.0;
    double segregmean=0.0;
    double wamean=0.0;
    pdf_print_section_title(&page_width, &page_height, title);
    /* PDF/UA: two header rows (one per printed line, column 0 has an
       empty second-line cell), one TR per locus and the All row */
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    ly  = page_height;
    /* one header row: each column label is one TH, also when it is
       printed on two lines */
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[0], "Locus");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: Locus */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[1]-10.0, "Relative");
    pdf_print_line_element(lx, ly - LINESTRETCH, offset[1], "mutation rate");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: Relative mutation rate */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    if(wattersons!=NULL)
    {
        pdf_print_line_element(lx, ly, offset[2]-7.0, "Watterson's");
        symbol_Theta(lx+offset[2],ly ,11, -1);
        pdf_print_line_element(lx, ly - LINESTRETCH, offset[2], "(per site)");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: Watterson's Theta (per site) */
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        pretty_ua_begin_content(page);
        pdf_print_line_element(lx, ly, offset[3]+10.0, "Segregating");
        pdf_print_line_element(lx, ly - LINESTRETCH, offset[3], "sites");
    }
    else
    {
        pdf_print_line_element(lx, ly, offset[2], "Number of alleles");
    }
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: Segregating sites / Number of alleles */
    pretty_ua_pop(); /* TR: header row */
    pdf_advance(&page_height);
    pdf_advance(&page_height);
    //ly = page_height;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    for (locus=0; locus < loci; locus++)
    {
        HPDF_Page_SetFontAndSize (page, helv, 10.0);
        mysnprintf(st,STRSIZE,"%5li",locus+1);
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_print_line_element(lx, page_height, offset[0], st);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD */
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_print_line_element2(lx, page_height, offset[1], (double) murates[locus],5,5);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD */
        mumean += (murates[locus] - mumean)/(locus+1);
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        if(wattersons != NULL)
        {
	  pdf_print_line_element2(lx, page_height, offset[2], (double) wattersons[locus],2,8);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TD */
            mysnprintf(st,STRSIZE,"%6li",segregs[locus]);
            pretty_ua_push(HPDF_UA_ROLE_TD);
            pretty_ua_begin_content(page);
            pdf_print_line_element(lx, page_height, offset[3], st);
            wamean += (wattersons[locus] - wamean)/(locus+1);
            segregmean += (segregs[locus] - segregmean)/(locus+1);
        }
        else
        {
            mysnprintf(st,STRSIZE,"%6li",segregs[locus]);
            pdf_print_line_element(lx, page_height, offset[2], st);
            segregmean += (segregs[locus] - segregmean)/(locus+1);
        }
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD */
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height);
    }
    mysnprintf(st,STRSIZE,"%6s","All");
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, page_height, offset[0], st);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_print_line_element2(lx, page_height, offset[1], mumean,5,5);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    if (wattersons!=NULL)
    {
        pdf_print_line_element2(lx, page_height, offset[2], wamean,2,8);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD */
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_print_line_element2(lx, page_height, offset[3], segregmean,5,1);
    }
    else
        pdf_print_line_element2(lx, page_height, offset[2], segregmean,5,1);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD */
    pretty_ua_pop(); /* TR: All */
    pretty_ua_pop(); /* TABLE */
}

///
/// start a new page and print the section title on top of page
void pdf_print_section_title(double *page_width, double * mypage_height, char *title)
{
    double w;
    // setup new page and title
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 18.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    *mypage_height = (double) HPDF_Page_GetHeight(page) - 75.0;
    *page_width = (double) HPDF_Page_GetWidth(page);
    *mypage_height -= 20.0;
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((*page_width - w)/2.0, *mypage_height, title);
    pretty_ua_end_content(page);
    pretty_ua_pop();
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    *mypage_height -= 20.0;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, *mypage_height, *page_width-50.0, *mypage_height);
    pretty_ua_end_artifact(page);
    *mypage_height -= 20.0;
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

///
/// print title on every page with page number
int pdf_print_header(char *title)
{
    double w;
    double page_width;
    char *fulltitle;
    
    fulltitle = (char*) mycalloc(255,sizeof(char));
    /* Print the title of the page (with positioning center). */
    mysnprintf(fulltitle,LINESIZE,"%s -- %i",title, page_counter);
    //printf("%s\n",fulltitle);
    w = (double) HPDF_Page_TextWidth(page, fulltitle);
    /* Start to print text. */
    HPDF_Page_BeginText(page);
    /* Move the position of the text to center */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    float xx =  (float) (page_width - w - 50);
    float yy = (float) ( page_height - 50);
    //HPDF_Page_MoveTo(page, xx, yy);
    /* Print title with pagenumber to rightadjusted */
    HPDF_Page_TextOut(page, xx, yy, fulltitle);
    /* Finish to print text. */
    HPDF_Page_EndText(page);
    
    myfree(fulltitle);
    
    return 0;
}

void pdf_print_contents_at(double x, double y, char *title)
{
    /* Several callers (string literals and pdf_printf()-family format
       strings alike) end their text in a trailing '\n' out of printf
       habit. HPDF_Page_TextOut() doesn't treat '\n' as a line break --
       it just draws the control character as a real glyph, which has no
       mapping in any of our fonts (PDF/UA-1 flags this: ISO 14289-1:2014
       7.21.7/2, 7.21.8). Strip it here, once, for every caller, working
       on a local copy since title may be a string literal. */
    char stripped[LINESIZE];
    size_t len;
    mysnprintf(stripped, LINESIZE, "%s", title);
    len = strlen(stripped);
    while (len > 0 && (stripped[len-1] == '\n' || stripped[len-1] == '\r'))
    {
        stripped[--len] = '\0';
    }
    /* Padding with runs of spaces (fixed-width names, right-aligned
       numbers) is layout, not text (accessibility checkers flag it): draw
       each piece between such runs at exactly the x it had in the padded
       string, keeping one space at the end of a piece that is followed by
       more text. Leading and trailing spaces are not drawn. */
    {
        char piece[LINESIZE];
        char prefix[LINESIZE];
        size_t i = 0;
        size_t n = len;
        HPDF_Page_BeginText(page);
        while (i < n)
        {
            size_t s = i;
            size_t e;
            size_t k;
            double off;
            while (s < n && stripped[s] == ' ')
                s++;
            if (s >= n)
                break;
            e = s;
            while (e < n && !(stripped[e] == ' ' && (e + 1 >= n || stripped[e+1] == ' ')))
                e++;
            memcpy(prefix, stripped, s);
            prefix[s] = '\0';
            off = s > 0 ? (double) HPDF_Page_TextWidth(page, prefix) : 0.0;
            memcpy(piece, stripped + s, e - s);
            k = e - s;
            for (i = e; i < n && stripped[i] == ' '; i++)
                ;
            if (i < n)
                piece[k++] = ' ';
            piece[k] = '\0';
            HPDF_Page_TextOut(page, (float) (x + off), (float) y, piece);
        }
        HPDF_Page_EndText(page);
    }
}

///
/// print first title page
int pdf_master_title(char *title)
{
#ifdef MPI
    int cpus;
#endif
    double w;
    double page_width;
    char newtitle[LINESIZE];
    
    get_time (pdf_time, "%H:%M:%S");
    
    /* Move the position of the text to center */
    
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    /* Print the title of the page (with positioning center). */
    HPDF_Page_SetFontAndSize (page, helvob, 24.0);
    
    MYSNPRINTF(newtitle,(size_t) (page_width-110)/10, "%s",title);
    w = (double) HPDF_Page_TextWidth(page, newtitle);
    //*left_margin = 55;
    /* Start to print text. */
    ////HPDF_Page_BeginText(page);
    /* Print title centered */
    page_height -= 100;
    pretty_ua_push(HPDF_UA_ROLE_H1);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height, newtitle);
    pretty_ua_end_content(page);
    pretty_ua_pop();
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    page_height -= 26;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 12.0);
    page_height -= 24;
    pretty_ua_push(HPDF_UA_ROLE_P);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(55, page_height, "POPULATION SIZE, MIGRATION, DIVERGENCE, ASSIGNMENT, HISTORY");
    pdf_advance(&page_height);
    pdf_print_contents_at(55, page_height, "Bayesian inference using the structured coalescent");
    pdf_advance(&page_height);
    pdf_printf(55, page_height, 'L', "Migrate-n version %s [%s]",MIGRATEVERSION, MIGRATESUBVERSION);
#ifdef BEAGLE
    pdf_advance(&page_height);
    pdf_printf(55, page_height, 'L',"  Using HMSBEAGLE likelihood calculators\n");
#endif
#ifdef AVX
    pdf_advance(&page_height);
    pdf_printf(55, page_height, 'L',"  Using Intel AVX (Advanced Vector Extensions)\n");
#endif

#ifdef MPI
    pdf_advance(&page_height);
    pdf_printf(55, page_height, 'L', "  Compiled for PARALLEL computer architectures\n");
    pdf_advance(&page_height);
    cpus = numcpu - 1;
    pdf_printf(55, page_height, 'L', "  One master and %i compute nodes are available.\n", cpus);
#endif
#ifdef THREAD
    pdf_advance(&page_height);
    pdf_printf(55, page_height, 'L',"  Compiled for a SYMMETRIC multiprocessors\n");
#endif
#ifdef GRANDCENTRAL
    pdf_advance(&page_height);
    pdf_printf(55, page_height, 'L',"  Compiled for a SYMMETRIC multiprocessors (Grandcentral)\n");
#endif
#ifdef FAST_EXP
    pdf_advance(&page_height);
    pdf_printf(55, page_height,  'L',"  Fast approximation to Exp() and Log() used\n");
#endif
    pdf_advance(&page_height);
    pdf_print_time(55, &page_height, "Program started at ");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    firstpage = page;
    timestampy = page_height;
    // here the end time stamp will be printed at the very end the run
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    // print migrate logo
    HPDF_Page_SetLineWidth(page, 1);
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    HPDF_Page_SetRGBFill(page, 0.99f, 0.f, 0.f);
    pdf_migrate_logo(-1400, -1435 - LETTERADJUST, 100.0);
    HPDF_Page_SetRGBFill(page, 0.f, 0.1f, 0.9f);
    pdf_migrate_logo(-1364, -1435  - LETTERADJUST, 100.0);
    HPDF_Page_SetLineWidth(page, 4);
    pdf_migrate_logo_lines(-1400, -1435 - LETTERADJUST, 100.0);
    pretty_ua_end_artifact(page);
    page_height = page_height - 3*LINESTRETCH;
    return 0;
}

int pdf_write_file(option_fmt *options)
{
    /* closes the structure elements and frees the tagging context; must
       run before the save */
    pretty_ua_finish_document();
    /* pdf-outfile=NO: no PDF report (not a file named NO) */
    const char *pn = options->pdfoutfilename;
    if (!((pn[0] == 'N' || pn[0] == 'n') && (pn[1] == 'O' || pn[1] == 'o') && pn[2] == '\0'))
      HPDF_SaveToFile(doc, options->pdfoutfilename);
    return 0;
}

///
/// print elements of Bayesian table for character variables
double pdf_print_line_element(double lx, double ly, double offset, char *title)
{
    double w=0;
    w = (double) HPDF_Page_TextWidth(page, title);
    if(offset>=0)
        pdf_print_contents_at(lx+offset-w, ly, title);
    else
        pdf_print_contents_at(lx-offset, ly, title);
    return w;
}

///
/// print elements of Bayesian table for double variables
double pdf_print_line_element2(double lx, double ly, double offset, double value, int fmt1, int fmt2)
{
  char sign[]=" ";
    double w=0;
    char title[100];
    if (fabs(value)>(double) HUGE)
      {
	if (value<0)
	  mysnprintf(sign,2,"-");
	mysnprintf(title,sizeof(title),"%sHUGE",sign);
      }
    else
      mysnprintf(title,sizeof(title),"%*.*f",fmt1,fmt2,value);
    w = (double) HPDF_Page_TextWidth(page, title);
    if(offset>=0)
        pdf_print_contents_at(lx+offset-w, ly, title);
    else
        pdf_print_contents_at(lx-offset, ly, title);
    return w;
}


void pdf_print_line_theta(double lx, double ly, double offset, long j)
{
    char tempstring[STRSIZE];
    char * thetatitle="\xce\x98"; /* U+0398 THETA */
    if(j < 0)
        mysnprintf(tempstring,STRSIZE," ");
    else
        mysnprintf(tempstring,STRSIZE,"%li",j+1);
    HPDF_Page_SetFontAndSize (page, symb, 11.0);
    pdf_print_contents_at(lx-offset,ly,thetatitle);
    HPDF_Page_SetFontAndSize (page, symb, 8.0);
    pdf_print_contents_at(lx-offset+10,ly-4,tempstring);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}
void pdf_print_line_growth(double lx, double ly, double offset, long j)
{
    char tempstring[STRSIZE];
    char * growthtitle="g";
    if(j < 0)
        mysnprintf(tempstring,STRSIZE," ");
    else
        mysnprintf(tempstring,STRSIZE,"%li",j+1);
    HPDF_Page_SetFontAndSize (page, helv, 11.);
    pdf_print_contents_at(lx-offset,ly,growthtitle);
    HPDF_Page_SetFontAndSize (page, symb, 8.0);
    pdf_print_contents_at(lx-offset+10,ly-4,tempstring);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

void pdf_print_line_mlf(double lx, double ly, double offset, long j)
{
    char tempstring[STRSIZE];
    char * growthtitle="\xce\xb1"; /* U+03B1 alpha */
    if(j < 0)
        mysnprintf(tempstring,STRSIZE," ");
    else
        mysnprintf(tempstring,STRSIZE,"%li",j+1);
    HPDF_Page_SetFontAndSize (page, symb, 11.0);
    pdf_print_contents_at(lx-offset,ly,growthtitle);
    HPDF_Page_SetFontAndSize (page, symb, 8.0);
    pdf_print_contents_at(lx-offset+10,ly-4,tempstring);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

void pdf_print_line_species(char *title, double lx, double ly, double offset, long frompop, long topop)
{
    char tempstring[STRSIZE];
    char tostring[STRSIZE];
    // title is either "D" or "s";
    if(topop < 0)
        mysnprintf(tostring,STRSIZE,"+");
    else
        mysnprintf(tostring,STRSIZE,"%li",topop+1);
    mysnprintf(tempstring,STRSIZE,"%li->%s",frompop+1,tostring);
    HPDF_Page_SetFontAndSize (page, symb, 11.0);
    pdf_print_contents_at(lx-offset,ly,title);
    HPDF_Page_SetFontAndSize (page, symb, 8.0);
    pdf_print_contents_at(lx-offset+10,ly-4,tempstring);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

/// print rate line
void pdf_print_line_rate(double lx, double ly, double offset, long j, long exponent)
{
    char tempstring[STRSIZE];
    char * rtitle="\xce\xbc"; /* U+03BC mu */
    if(j < 0)
        mysnprintf(tempstring,STRSIZE," ");
    else
        mysnprintf(tempstring,STRSIZE,"%li",j+1);
    HPDF_Page_SetFontAndSize (page, symb, 10.0);
    pdf_print_contents_at(lx-offset,ly,rtitle); // print mu
    HPDF_Page_SetFontAndSize (page, symb, 8.0);
    pdf_print_contents_at(lx-offset+10,ly-4,tempstring);//print locus number as subscript
    
    HPDF_Page_SetFontAndSize (page, symb, 10.0);
    mysnprintf(tempstring,STRSIZE,"[10");
    pdf_print_contents_at(lx-offset+13,ly,tempstring); //print the scale should look like this [x10-5]
    HPDF_Page_SetFontAndSize (page, symb, 8.0);
    mysnprintf(tempstring,STRSIZE,"%li",exponent);
    pdf_print_contents_at(lx-offset+26,ly+4,tempstring); // print the exponent as superscript
    HPDF_Page_SetFontAndSize (page, symb, 10.0);
    mysnprintf(tempstring,STRSIZE,"]");
    pdf_print_contents_at(lx-offset+35,ly,tempstring);
    
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

///
/// pretty print the M values
void  pdf_print_line_mig(char *migtitle, double lx, double mypage_height, double offset, long frompop, long topop)
{
    double w;
    char tostring[STRSIZE];
    char tempstring[STRSIZE];
    if(topop < 0)
        mysnprintf(tostring,STRSIZE,"+");
    else
        mysnprintf(tostring,STRSIZE,"%li",topop+1);
    mysnprintf(tempstring,STRSIZE,"%li->%s",frompop+1,tostring);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    pdf_print_contents_at(lx-offset, mypage_height,migtitle);
    w = (double) HPDF_Page_TextWidth(page, migtitle);
    HPDF_Page_SetFontAndSize (page, helv, 8.0);
    pdf_print_contents_at(lx-offset+w,mypage_height-4,tempstring);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}


///
/// Print Bayesian table header
/// and report the width of the text in the headerline
void pdf_print_bayestableheader(double mypage_height, double myleft_margin, double right_margin, double *offset)
{
  (void) right_margin;
  double lx = myleft_margin;
  double ly = mypage_height;
    if (ua_repeat_header)
    {   /* repeat on a continuation page: decoration */
        static const char *labels[9] = {"Locus", "Parameter", "HPD95lo", "HPD50lo", "Mode",
                                        "HPD50hi", "HPD95hi", "Median", "Mean"};
        int k;
        pretty_ua_begin_artifact(page);
        for (k = 0; k < 9; k++)
            pdf_print_line_element(lx, ly, offset[k], (char *) labels[k]);
        pretty_ua_end_artifact(page);
        return;
    }
    /* one TR of column TH cells, attached to the caller's TABLE */
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[0], "Locus");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[1], "Parameter");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    // HPD interval bounds, not percentiles (see calc_hpd_credibility in bayes.c)
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[2], "HPD95lo");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[3], "HPD50lo");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[4], "Mode");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[5], "HPD50hi");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[6], "HPD95hi");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[7], "Median");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, ly, offset[8], "Mean");
    pretty_ua_end_content(page);
    pretty_ua_pop();
    pretty_ua_pop(); /* TR */
}

// Parameter        2.5%%      25.0%%   median    75.0%%   97.5%%     mode     mean\n"

///
/// print Bayesian table
void pdf_print_bayestable(world_fmt *world)
{
    int fmt1=8;
    int fmt2=5;
    double mu;
    long lmu;
    double meanmu;
    long j0, j;
    long l;
    long size = world->numparam;
    long npp = size ;
    long nps = world->numparamcumvec[SPLITSTDPRIOR];
    long npg = world->numparamcumvec[GROWTHPRIOR];
    double lx;
    double *offset;
    bayes_fmt * bayes = world->bayes;
    bayeshistogram_fmt * hist;
    species_fmt *s;

    page_height = (double) HPDF_Page_GetHeight(page);
    double page_width = (double) HPDF_Page_GetWidth(page);

    left_margin = 60;
    double right_margin = page_width - 60;

    //    double w;

    char st[STRSIZE];
    char st2[STRSIZE]; // /ActualText for symb-drawn parameter cells
    char title[100] = "Bayesian Analysis: Posterior distribution table";
    long frompop;
    long topop;
    long locus;
    /* rows: loci, All (product of the per-locus marginals) and, when the
       joint multi-locus combination ran, Joint */
    long end = world->loci > 1 ? world->loci + 1 + (bayes->jointrow ? 1 : 0) : 1;
    long start = world->options->tersepdf ? (world->loci > 1 ? world->loci : 0) : 0;
    //column to to right-align the table columns
    offset = (double *) mycalloc(9,sizeof(double));
    offset[0] = -1; //left align
    offset[1] = -40;
    offset[2] = 135;
    offset[3] = 191;
    offset[4] = 247;
    offset[5] = 303;
    offset[6] = 359;
    offset[7] = 415;
    offset[8] = 471;
    pdf_print_section_title(&page_width, &page_height, title);
    //page_height -= 126;
    lx = left_margin;
    page_height -= 20;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(left_margin, page_height, right_margin, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    /* one TABLE for the whole table, continuation pages included */
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pdf_print_bayestableheader(page_height, left_margin, right_margin, offset);
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(left_margin, page_height, right_margin, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    for(locus=start; locus < end; locus++)
    {
        if(locus < world->loci && world->data->skiploci[locus])
	  continue;
	else
	  {
            mu = 1.0; //used to adjust values for rate estimates for others this is 1.
            hist = &bayes->histogram[locus];
            if(locus == world->loci)
              {
                strcpy(st,"  All ");
                if (bayes->jointrow)   /* the product of the per-locus marginals */
                  hist = &bayes->histogram[world->loci + 1];
              }
            else if(locus == world->loci + 1)
              {
                strcpy(st,"Joint ");
                hist = &bayes->histogram[world->loci + 2];   /* the joint values, flagged ones too */
              }
            else
                mysnprintf(st,STRSIZE,"%5li ",locus + 1);

            for(j0=0; j0< size; j0++)
            {
	      if(shortcut(j0,world,&j))
		{
		  continue;
		}
	      pretty_ua_push(HPDF_UA_ROLE_TR);
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      /* "Joint*": large genealogy-sampling error */
	      pdf_print_line_element(lx, page_height, offset[0],
				     (locus == world->loci + 1 && jc_param_flagged(world, j)) ? "Joint*" : st);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD: locus */
	      /* parameter cell: each branch opens its own content span
	         (symb-only cells with /ActualText), closed after the chain */
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      if(j < world->numpop)
                {
		  mysnprintf(st2,STRSIZE,"\xce\x98%li",j0+1);
		  pretty_ua_begin_content_with_actual_text(page, st2);
		  pdf_print_line_theta(lx, page_height, offset[1], j0);
		  fmt1 = 8;
		  fmt2 = 5;
                }
	      else if (j< world->numpop2)
		{
		  pretty_ua_begin_content(page);
		  m2mm(j0,world->numpop,&frompop, &topop);
		  if(world->options->usem)
		    {
		      pdf_print_line_mig("M", lx, page_height, offset[1], frompop, topop);
		      fmt1 = 8;
		      if (strchr (SEQUENCETYPES, world->options->datatype))
			fmt2 = 1;
		      else
			fmt2 = 3;
		    }
		  else
		    {
		      pdf_print_line_mig("xNm", lx, page_height, offset[1], frompop, topop);
		      fmt1 = 8;
		      fmt2 = 5;
		    }
		}
	      else if (world->bayes->mu && j==world->numpop2)
		{
		  // rate modifier used
		  if(locus>=world->loci && end>1)
		    {
		      meanmu = 0.;
		      for(l=0;l<world->loci;l++)
			{
			  meanmu += world->options->meanmu[l];
			}
		      meanmu /= world->loci;
		      lmu = (long) (floor( log10(hist->modes[j] * meanmu)));
		      mu = meanmu * pow(10. , -lmu);
		    }
		  else
		    {
		      lmu = (long) (floor( log10(hist->modes[j]*world->options->meanmu[locus])));
		      mu = world->options->meanmu[locus] * pow(10. , -lmu);
		    }
		  mysnprintf(st2,STRSIZE,"\xce\xbc [10%ld]",lmu);
		  pretty_ua_begin_content_with_actual_text(page, st2);
		  pdf_print_line_rate(lx, page_height, offset[1], -1, lmu);
		  fmt1 = 8;
		  fmt2 = 5;
		}
	      else if (world->has_speciation && j < nps)
		{
		  pretty_ua_begin_content(page);
		  // speciation
		  s = get_which_species_model(j,world->species_model,world->species_model_size);
		  if (j == s->paramindex_mu)
		    {
		      pdf_print_line_mig("D", lx, page_height, offset[1], s->from, s->to);
		    }
		  else
		    {
		      pdf_print_line_mig("S", lx, page_height, offset[1], s->from, s->to);
		    }
		  fmt1 = 8;
		  fmt2 = 5;
		}
	      else if(world->has_growth && j < npg)
		{
		  long d=j0-nps;
		  pretty_ua_begin_content(page);
		  while (d < world->options->growpops_numalloc && world->options->growpops[d]==0)
		    {
		      d++;
		    }
		  pdf_print_line_growth(lx, page_height, offset[1], d);
		  fmt1 = 8;
		  fmt2 = 5;
		}
	      else if(world->has_mlalpha && world->tri_mlalpha != FIXED && j < npp)
		{
		  long d=j0-npg;
		  while (d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
		    {
		      d++;
		    }
		  mysnprintf(st2,STRSIZE,"\xce\xb1%li",d+1);
		  pretty_ua_begin_content_with_actual_text(page, st2);
		  pdf_print_line_mlf(lx, page_height, offset[1], d);
		  fmt1 = 8;
		  fmt2 = 5;
		}
	      else
		{
		  /* nothing drawn: still open a span for the end below */
		  pretty_ua_begin_content(page);
		}
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD: parameter */

	      // reset the to helvetica from symbol or small helvetica
	      HPDF_Page_SetFontAndSize (page, helv, 10.0);
	      //if (j<world->numpop2 && world->options->custm2[j]!='d')
	      //  {
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_print_line_element2(lx, page_height, offset[2], (double) (mu * hist->cred95l[j]),fmt1,fmt2);
	      pretty_ua_end_content(page);
	      pretty_ua_pop();
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_print_line_element2(lx, page_height, offset[3], (double) (mu * hist->cred50l[j]),fmt1,fmt2);
	      pretty_ua_end_content(page);
	      pretty_ua_pop();
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_print_line_element2(lx, page_height, offset[4], (double) (mu * hist->modes[j]),fmt1,fmt2);
	      pretty_ua_end_content(page);
	      pretty_ua_pop();
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_print_line_element2(lx, page_height, offset[5], (double) (mu * hist->cred50u[j]),fmt1,fmt2);
	      pretty_ua_end_content(page);
	      pretty_ua_pop();
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_print_line_element2(lx, page_height, offset[6], (double) (mu * hist->cred95u[j]),fmt1,fmt2);
	      pretty_ua_end_content(page);
	      pretty_ua_pop();
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_print_line_element2(lx, page_height, offset[7], (double) (mu * hist->medians[j]),fmt1,fmt2);
	      pretty_ua_end_content(page);
	      pretty_ua_pop();
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_print_line_element2(lx, page_height, offset[8], (double) (mu * hist->means[j]),fmt1,fmt2);
	      pretty_ua_end_content(page);
	      pretty_ua_pop();
	      pretty_ua_pop(); /* TR */
	      page_height -= LINESTRETCH;
	      //  }
	      if(page_height < 55)
		{
		  pdf_new_page("");
		  page_height = (double) HPDF_Page_GetHeight(page);
		  page_width = (double) HPDF_Page_GetWidth(page);
		  page_height -= 50;
		  lx = left_margin;
		  page_height -= 20;
		  pretty_ua_begin_artifact(page);
		  pdf_draw_line(left_margin, page_height, right_margin, page_height);
		  pretty_ua_end_artifact(page);
		  page_height -= 20;
		  ua_repeat_header = TRUE;
		  pdf_print_bayestableheader(page_height, left_margin, right_margin, offset);
		  ua_repeat_header = FALSE;
		  page_height -= 20;
		  pretty_ua_begin_artifact(page);
		  pdf_draw_line(left_margin, page_height, right_margin, page_height);
		  pretty_ua_end_artifact(page);
		  pdf_advance(&page_height);
		}
	    }
	    pretty_ua_begin_artifact(page);
	    pdf_draw_line(left_margin, page_height, right_margin, page_height);
	    pretty_ua_end_artifact(page);
	    pdf_advance(&page_height);
	  } // only when loci contains info
    } // over all loci
    pretty_ua_pop(); /* TABLE */
    myfree(offset);
    if (bayes->jointrow && world->loci > 1)
    {   /* what the two combined rows are */
        long jj0, jj, nf = 0;
        pdf_advance(&page_height);
        pretty_ua_push(HPDF_UA_ROLE_P);
        pretty_ua_begin_content(page);
        pdf_printf(left_margin, page_height, 'L', "%s",
                   "All: the product of the per-locus marginal posteriors (each parameter on its own);");
        pdf_advance(&page_height);
        pdf_printf(left_margin, page_height, 'L', "%s",
                   "Joint: the joint multi-locus combination (used by the posterior plots, except Joint*).");
        for (jj0 = 0; jj0 < world->numparam; jj0++)
            if (!shortcut(jj0, world, &jj) && jj == jj0 && jc_param_flagged(world, jj))
                nf++;
        if (nf > 0)
        {
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height, 'L', "%s",
                       "Joint*: large genealogy-sampling error, not to be trusted; the plots and the other");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height, 'L', "%s",
                       "tables use All for it. More genealogies per locus (longer chains or replicates)");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height, 'L', "%s",
                       "are needed to confirm it (see the Monte Carlo error table).");
        }
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* P */
        pdf_advance(&page_height);
    }
    pdf_print_citation("Bayesian inference", world);
}

/// the Monte Carlo error table of the joint multi-locus combination (rows
/// from jc_mcerr_rows()) on a new page
void pdf_joint_mcerr_table(world_fmt *world)
{
  static const char *heads[8] = {"Parameter", "Median", "MC error", "Block low", "Block high",
                                 "Post. sd", "Boot err", "Status"};
  static const double xs[8] = {55, 160, 215, 270, 325, 380, 435, 490};
  jc_mcerr_row *rows;
  long n, i, c, nblock;
  boolean byrep;
  double bootess, w, page_width;
  char title[LINESIZE], line[LINESIZE], cell[8][64];
  n = jc_mcerr_rows(world, &rows);
  if (n == 0)
    return;
  jc_mcerr_info(world, &nblock, &byrep, &bootess);
  left_margin = 55;
  mysnprintf(title, LINESIZE, "Joint multi-locus combination: Monte Carlo errors");
  pdf_new_page("");
  HPDF_Page_SetFontAndSize(page, helvob, 16.0);
  w = (double) HPDF_Page_TextWidth(page, title);
  page_height = (double) HPDF_Page_GetHeight(page);
  page_width = (double) HPDF_Page_GetWidth(page);
  pretty_ua_push(HPDF_UA_ROLE_H2);
  pretty_ua_begin_content(page);
  pdf_print_contents_at((page_width - w) / 2, page_height - 100, title);
  pretty_ua_end_content(page);
  pretty_ua_pop(); /* H2 */
  HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
  page_height -= 126;
  pretty_ua_begin_artifact(page);
  pdf_draw_line(50, page_height, page_width - 50, page_height);
  pretty_ua_end_artifact(page);
  HPDF_Page_SetFontAndSize(page, helv, 10.0);
  pdf_advance(&page_height);
  pretty_ua_push(HPDF_UA_ROLE_P);
  pretty_ua_begin_content(page);
  mysnprintf(line, LINESIZE, "MC error: the combination repeated on %li %s; a lower bound for the", nblock,
             byrep ? "groups of replicates" : "stretches of each locus' chain");
  pdf_print_contents_at(left_margin, page_height, line);
  pdf_advance(&page_height);
  pdf_print_contents_at(left_margin, page_height,
                        "differences between independent runs. Boot err: genealogy-sampling error (block bootstrap");
  pdf_advance(&page_height);
  mysnprintf(line, LINESIZE, "over each locus' genealogies; median reweighting ESS %.0f). Joint*: not to be trusted, plots and tables use All.",
             bootess);
  pdf_print_contents_at(left_margin, page_height, line);
  pretty_ua_end_content(page);
  pretty_ua_pop(); /* P */
  pdf_advance(&page_height);
  pdf_advance(&page_height);
  pretty_ua_push(HPDF_UA_ROLE_TABLE);
  pretty_ua_push(HPDF_UA_ROLE_TR);
  for (c = 0; c < 8; c++)
    {
      pretty_ua_push(HPDF_UA_ROLE_TH);
      pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
      pretty_ua_begin_content(page);
      pdf_print_contents_at(xs[c], page_height, (char *) heads[c]);
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* TH */
    }
  pretty_ua_pop(); /* TR: header */
  pdf_advance(&page_height);
  pretty_ua_begin_artifact(page);
  pdf_draw_line(50, page_height, page_width - 50, page_height);
  pretty_ua_end_artifact(page);
  pdf_advance(&page_height);
  for (i = 0; i < n; i++)
    {
      jc_mcerr_row *r = &rows[i];
      mysnprintf(cell[0], 64, "%.24s", r->name);
      mysnprintf(cell[1], 64, "%.5g", r->median);
      mysnprintf(cell[2], 64, "%.4g", r->mcerr);
      mysnprintf(cell[3], 64, "%.5g", r->blo);
      mysnprintf(cell[4], 64, "%.5g", r->bhi);
      mysnprintf(cell[5], 64, "%.4g", r->sd);
      if (r->booterr < 0.0) mysnprintf(cell[6], 64, "-"); else mysnprintf(cell[6], 64, "%.4g", r->booterr);
      mysnprintf(cell[7], 64, "%s", r->flagged ? "Joint*" : (r->ratio > 0.25 ? "large MC" : "ok"));
      pretty_ua_push(HPDF_UA_ROLE_TR);
      for (c = 0; c < 8; c++)
        {
          pretty_ua_push(HPDF_UA_ROLE_TD);
          pretty_ua_begin_content(page);
          pdf_print_contents_at(xs[c], page_height, cell[c]);
          pretty_ua_end_content(page);
          pretty_ua_pop(); /* TD */
        }
      pretty_ua_pop(); /* TR */
      pdf_advance(&page_height);
    }
  pretty_ua_pop(); /* Table */
  myfree(rows);
}


///
/// print out the acceptance ratios for all the different Bayesian updates
void
pdf_bayes_print_accept(world_fmt *world)
{
    char title[LINESIZE];
    double w;
    left_margin = 55;
    double page_width;
    long j0,j=0;             //used to loop over all parameters
    long topop    =0;   // indicator into the parameter vector, specifying originating population
    long frompop  =0;   // receiving population
    char *stempo;       // string variable holding print-string
    char *stemp;        // pointer to string, seems to be need to don't get MYREAL free warnings
    long trials   =0;   //
    long accept   =0;
    long numpop = world->numparamcumvec[THETAPRIOR];
    long numpop2 = world->numparamcumvec[MIGPRIOR];
    long npr = world->numparamcumvec[RATEPRIOR];
    long nps = world->numparamcumvec[SPLITSTDPRIOR];
    long npg = world->numparamcumvec[GROWTHPRIOR];
    long npa = world->numparam;

    bayes_fmt *bayes = world->bayes;
    species_fmt *  s;
    stempo = (char *) mycalloc(LINESIZE,sizeof(char));
    stemp = stempo;

    mysnprintf(title,LINESIZE,"Acceptance ratios for all parameters and the genealogies");
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);

    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);

    pdf_advance(&page_height);
    pdf_advance(&page_height);

    // This needs more attention but will need more stuff to safe

    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(left_margin, page_height, "Parameter");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(250, page_height, "Accepted changes");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(450, page_height, "Ratio");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_pop(); /* TR: header */
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);


    for(j0=0; j0 < npa; j0++)
      {
	if(shortcut(j0,world,&j))
	  {
	    continue;
	  }
	else
	  {
	    accept = world->accept_archive[j];
	    trials = world->trials_archive[j];
	    assert(trials>0);
	    if(j<numpop) //theta
	      {
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		/* Theta is drawn only with the symb font */
		mysnprintf(stemp,LINESIZE,"\xce\x98%li",j0+1);
		pretty_ua_begin_content_with_actual_text(page, stemp);
		symbol_Theta(left_margin, page_height, 12, j0+1);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: symbol */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(250, page_height, 'L', "%8li/%-8li",accept,trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: accepted/trials */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) accept/trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: ratio */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
	      }
	    else if (j < numpop2)
	      {
		m2mm (j0, world->numpop, &frompop, &topop);
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		symbol_M(left_margin, page_height, 12, frompop+1, topop+1, world->options->usem);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: symbol */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(250, page_height, 'L', "%8li/%-8li", accept,trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: accepted/trials */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) accept/trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: ratio */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
		memset(stemp,0,sizeof(char)*(LINESIZE-1));
	      }
	    else if(bayes->mu && j == numpop2)
	      {
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		symbol_R(left_margin, page_height, 12, -1);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: symbol */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(250, page_height, 'L', "%8li/%-8li",accept,trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: accepted/trials */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) accept/trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: ratio */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
	      }
	    else  if(world->has_speciation && j < nps)
	      {
		s = get_which_species_model(j, world->species_model,world->species_model_size);
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
                symbol_D(left_margin, page_height, 12, s->from+1,s->to+1);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: symbol */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
                pdf_printf(250, page_height, 'L', "%8li/%-8li", accept, trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: accepted/trials */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
                pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) accept/trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: ratio */
		pretty_ua_pop(); /* TR */
                pdf_advance(&page_height);
		if (world->numparamvec[SPLITSTDPRIOR]>0)
		  {
		    /* second row (S), its own TR */
		    pretty_ua_push(HPDF_UA_ROLE_TR);
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    symbol_S(left_margin, page_height, 12, s->from+1,s->to+1);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: symbol */
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    pdf_printf(250, page_height, 'L', "%8li/%-8li",accept,trials);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: accepted/trials */
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) accept/trials);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: ratio */
		    pretty_ua_pop(); /* TR */
		    pdf_advance(&page_height);
		  }
	      }
	    else if(world->has_growth && j<npg)
	      {
		long d=j;
		while (d < world->options->growpops_numalloc && world->options->growpops[d]==0)
		  d++;
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		symbol_Growth(left_margin, page_height, 12, d+1);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: symbol */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(250, page_height, 'L', "%8li/%-8li", accept,trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: accepted/trials */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) accept/trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: ratio */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
	      }
	    else if(world->has_mlalpha && world->tri_mlalpha != FIXED && j<npa)
	      {
		long d=j;
		while (d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
		  d++;
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		symbol_mlf(left_margin, page_height, 12, d+1);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: symbol */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(250, page_height, 'L', "%8li/%-8li", accept,trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: accepted/trials */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) accept/trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: ratio */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
	      }
	  }
      }
    // accepted trees
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf(left_margin, page_height,'L', "Genealogies");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: label */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf(250, page_height, 'L', "%8li/%-8li", world->accept_archive[npa], world->trials_archive[npa]);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: accepted/trials */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) world->accept_archive[npa]/ world->trials_archive[npa]);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: ratio */
    pretty_ua_pop(); /* TR: Genealogies */
    pdf_advance(&page_height);
    // joint moves, only when used (as in bayes_print_accept())
    if (world->scaler_trials > 0)
      {
	pretty_ua_push(HPDF_UA_ROLE_TR);
	pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_printf(left_margin, page_height,'L', "Scaler (Theta*c, M/c)");
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD: label */
	pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_printf(250, page_height, 'L', "%8li/%-8li", world->scaler_accept, world->scaler_trials);
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD: accepted/trials */
	pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) world->scaler_accept / world->scaler_trials);
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD: ratio */
	pretty_ua_pop(); /* TR */
	pdf_advance(&page_height);
      }
    if (world->window_trials > 0)
      {
	pretty_ua_push(HPDF_UA_ROLE_TR);
	pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_printf(left_margin, page_height,'L', "Window (local M)");
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD: label */
	pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_printf(250, page_height, 'L', "%8li/%-8li", world->window_accept, world->window_trials);
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD: accepted/trials */
	pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_printf(450, page_height, 'L', "%8.5f", (MYREAL) world->window_accept / world->window_trials);
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD: ratio */
	pretty_ua_pop(); /* TR */
	pdf_advance(&page_height);
      }
    pretty_ua_pop(); /* TABLE */
    myfree(stempo);
}
///
/// print out the hyperprior information

void
pdf_bayes_print_hyperpriors(world_fmt *world)
{
    char title[LINESIZE];
    double w;
    left_margin = 55;
    double page_width;
    long j0,j=0;             //used to loop over all parameters
    long topop    =0;   // indicator into the parameter vector, specifying originating population
    long frompop  =0;   // receiving population
    char *stempo;       // string variable holding print-string
    char *stemp;        // pointer to string, seems to be need to don't get MYREAL free warnings
    long trials   =0;   //
    //long tc = world->numpop2 + world->bayes->mu + 2 * world->species_model_size; //position of genealogy accept rates
    bayes_fmt *bayes = world->bayes;
    hyper_fmt *hyperp = bayes->hyperp;
    species_fmt *  s;
    HPDF_UA_StructElem hyper_tabl_elem;
    HPDF_UA_StructElem hyper_tr_elem;
    HPDF_UA_StructElem hyper_td_elem;
    if (!bayes->hyperprior)
      return;
    stempo = (char *) mycalloc(LINESIZE,sizeof(char));
    stemp = stempo;
    mysnprintf(title,LINESIZE,"Hyperpriors");
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    
    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    
    pdf_advance(&page_height);
    pdf_advance(&page_height);
    hyper_tabl_elem = pretty_ua_push(HPDF_UA_ROLE_TABLE);
    (void) hyper_tabl_elem;
    hyper_tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
    (void) hyper_tr_elem;
    hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    
    // This needs more attention but will need more stuff to safe
    
    pdf_print_contents_at(left_margin, page_height, "Parameter");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: Parameter */
    hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(250, page_height, "Priormean/std");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: Priormean/std */
    hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(400, page_height, "PriorAlpha/std");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: PriorAlpha/std */
    hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(530, page_height, "N");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: N */
    pretty_ua_pop(); /* TR: header */
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    // population sizes
    for(j0=0; j0 < world->numpop; j0++)
    {
      j = world->bayes->map[j0][1];
      if((trials=hyperp[j].meann)>1)
	{
	  hyper_tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	  (void) hyper_tr_elem;
	  hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  (void) hyper_td_elem;
	  pretty_ua_begin_content(page);
	  symbol_Theta(left_margin, page_height, 12, j+1);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: symbol */
	  hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  (void) hyper_td_elem;
	  pretty_ua_begin_content(page);
	  pdf_printf(250, page_height, 'L', "%8.5f/%-8.5f",hyperp[j].mean,hyperp[j].meanstd);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: Priormean/std */
	  hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  (void) hyper_td_elem;
	  pretty_ua_begin_content(page);
	  pdf_printf(400, page_height, 'L', "%8.5f/%-8.5f", hyperp[j].alpha,hyperp[j].alphastd);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: PriorAlpha/std */
	  hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  (void) hyper_td_elem;
	  pretty_ua_begin_content(page);
	  pdf_printf(500, page_height, 'L', "%8li",trials);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: N */
	  pretty_ua_pop(); /* TR */
	  pdf_advance(&page_height);
	}
    }
    // migration rates
    for(j0=world->numpop; j0 < world->numpop2; j0++)
    {
      j = world->bayes->map[j0][1];
      if (j>=0)
	{
	  trials=hyperp[j].meann;
	  if(trials>1)
	    {
	      m2mm (j0, world->numpop, &frompop, &topop);
	      hyper_tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	      (void) hyper_tr_elem;
	      hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	      (void) hyper_td_elem;
	      pretty_ua_begin_content(page);
	      symbol_M(left_margin, page_height, 12, frompop+1, topop+1, world->options->usem);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD: symbol */
	      hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	      (void) hyper_td_elem;
	      pretty_ua_begin_content(page);
	      pdf_printf(250, page_height, 'L', "%8.5f/%-8.5f",hyperp[j].mean,hyperp[j].meanstd);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD: Priormean/std */
	      hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	      (void) hyper_td_elem;
	      pretty_ua_begin_content(page);
	      pdf_printf(400, page_height, 'L', "%8.5f/%-8.5f", hyperp[j].alpha,hyperp[j].alphastd);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD: PriorAlpha/std */
	      hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	      (void) hyper_td_elem;
	      pretty_ua_begin_content(page);
	      pdf_printf(500, page_height, 'L', "%8li",trials);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD: N */
	      pretty_ua_pop(); /* TR */
	      pdf_advance(&page_height);
	      memset(stemp,0,sizeof(char)*(LINESIZE-1));
	    }
	}
    }
    // accepted rate of mutation rate changes
    if(bayes->mu)
    {
      j = world->bayes->map[world->numpop2][1];
      trials=hyperp[j].meann;
      if(trials>1)
        {
	  j=world->numpop2;
	  hyper_tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	  (void) hyper_tr_elem;
	  hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  (void) hyper_td_elem;
	  pretty_ua_begin_content(page);
	  symbol_R(left_margin, page_height, 12, -1);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: symbol */
	  hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  (void) hyper_td_elem;
	  pretty_ua_begin_content(page);
	  pdf_printf(250, page_height, 'L', "%8.5f/%-8.5f",hyperp[j].mean,hyperp[j].meanstd);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: Priormean/std */
	  hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  (void) hyper_td_elem;
	  pretty_ua_begin_content(page);
	  pdf_printf(400, page_height, 'L', "%8.5f/%-8.5f", hyperp[j].alpha,hyperp[j].alphastd);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: PriorAlpha/std */
	  hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  (void) hyper_td_elem;
	  pretty_ua_begin_content(page);
	  pdf_printf(500, page_height, 'L', "%8li",trials);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: N */
	  pretty_ua_pop(); /* TR */
	  pdf_advance(&page_height);
        }
    }
    // accepted speciation times and variances
    if(world->has_speciation)
    {
      for(j=0; j < world->species_model_size;j++)
        {
            s = &world->species_model[j];
            j0 = world->numpop2 + bayes->mu + 2 * s->id;
	    trials=hyperp[j0].meann;
            if(trials>1)
	      {
		hyper_tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
		(void) hyper_tr_elem;
		hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
		(void) hyper_td_elem;
		pretty_ua_begin_content(page);
                symbol_D(left_margin, page_height, 12, s->from+1,s->to+1);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: symbol */
		hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
		(void) hyper_td_elem;
		pretty_ua_begin_content(page);
		pdf_printf(250, page_height, 'L', "%8.5f/%-8.5f",hyperp[j0].mean,hyperp[j0].meanstd);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: Priormean/std */
		hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
		(void) hyper_td_elem;
		pretty_ua_begin_content(page);
		pdf_printf(400, page_height, 'L', "%8.5f/%-8.5f", hyperp[j0].alpha,hyperp[j0].alphastd);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: PriorAlpha/std */
		hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
		(void) hyper_td_elem;
		pretty_ua_begin_content(page);
		pdf_printf(500, page_height, 'L', "%8li",trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: N */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
	      }

	    trials=hyperp[j0+1].meann;
            if(trials>1)
	      {
		hyper_tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
		(void) hyper_tr_elem;
		hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
		(void) hyper_td_elem;
		pretty_ua_begin_content(page);
                symbol_S(left_margin, page_height, 12, s->from+1,s->to+1);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: symbol */
		hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
		(void) hyper_td_elem;
		pretty_ua_begin_content(page);
		pdf_printf(250, page_height, 'L', "%8.5f/%-8.5f",hyperp[j0+1].mean,hyperp[j0+1].meanstd);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: Priormean/std */
		hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
		(void) hyper_td_elem;
		pretty_ua_begin_content(page);
		pdf_printf(400, page_height, 'L', "%8.5f/%-8.5f", hyperp[j0+1].alpha,hyperp[j0+1].alphastd);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: PriorAlpha/std */
		hyper_td_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
		(void) hyper_td_elem;
		pretty_ua_begin_content(page);
		pdf_printf(500, page_height, 'L', "%8li",trials);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: N */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
	      }
        }
    }
    pretty_ua_pop(); /* TABLE */
    myfree(stempo);
}

///
/// print out the autocorrelation in replicates and the effective sample size
void
pdf_bayes_print_ess(world_fmt *world)
{
    char title[LINESIZE];
    double w;
    left_margin = 55;
    double page_width;
    long j0=0;
    long j1=0;
    long j=0;             //used to loop over all parameters
    long topop    =0;   // indicator into the parameter vector, specifying originating population
    long frompop  =0;   // receiving population
    char *stempo;       // string variable holding print-string
    char *stemp;        // pointer to string, seems to be need to don't get MYREAL free warnings
    bayes_fmt *bayes = world->bayes;
    stempo = (char *) mycalloc(LINESIZE,sizeof(char));
    stemp = stempo;
    long tc = world->numparamcumvec[SPLITSTDPRIOR];
    //long tcg = world->numparamcumvec[GROWTHPRIOR];
    const MYREAL nl = (MYREAL) ess_loci(world);
    mysnprintf(title,LINESIZE,"MCMC-Autocorrelation and Effective MCMC Sample Size");
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);

    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);

    pdf_advance(&page_height);
    pdf_advance(&page_height);

    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(left_margin, page_height, "Parameter");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(200, page_height, "Autocorrelation");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(330, page_height, "ESS (sum)");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(450, page_height, "ESS per locus");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_pop(); /* TR: header */
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    // population sizes
    for(j0=0; j0 < world->numpop; j0++)
      {
	if(!strchr("c", world->options->custm2[j0]))
	  {
	    j = world->bayes->map[j0][1];
	    pretty_ua_push(HPDF_UA_ROLE_TR);
	    pretty_ua_push(HPDF_UA_ROLE_TD);
	    /* Theta is drawn only with the symb font */
	    mysnprintf(stemp,LINESIZE,"\xce\x98%li",j0+1);
	    pretty_ua_begin_content_with_actual_text(page, stemp);
	    symbol_Theta(left_margin, page_height, 12, j0+1);
	    pretty_ua_end_content(page);
	    pretty_ua_pop(); /* TD: symbol */
	    pretty_ua_push(HPDF_UA_ROLE_TD);
	    pretty_ua_begin_content(page);
	    pdf_printf(200, page_height, 'L', "%5.5f",world->auto_archive[j]);
	    pretty_ua_end_content(page);
	    pretty_ua_pop(); /* TD: autocorrelation */
	    pretty_ua_push(HPDF_UA_ROLE_TD);
	    pretty_ua_begin_content(page);
	    pdf_printf(330, page_height, 'L', "%10.2f", world->ess_archive[j]);
	    pretty_ua_end_content(page);
	    pretty_ua_pop(); /* TD: ESS sum */
	    pretty_ua_push(HPDF_UA_ROLE_TD);
	    pretty_ua_begin_content(page);
	    pdf_printf(450, page_height, 'L', "%10.2f", world->ess_archive[j] / nl);
	    pretty_ua_end_content(page);
	    pretty_ua_pop(); /* TD: ESS per locus */
	    pretty_ua_pop(); /* TR */
	    pdf_advance(&page_height);
	  }
      }
    // migration rates
    for(j0=world->numpop; j0 < world->numpop2; j0++)
      {
	if(!strchr("0c", bayes->custm2[j0]))
	  {
	    j = world->bayes->map[j0][1];
	    if (j>=0)
	      {
		m2mm (j0, world->numpop, &frompop, &topop);
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		symbol_M(left_margin, page_height, 12, frompop+1, topop+1, world->options->usem);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: symbol */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(200, page_height, 'L', "%5.5f",world->auto_archive[j]);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: autocorrelation */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(330, page_height, 'L', "%10.2f", world->ess_archive[j]);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: ESS sum */
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(450, page_height, 'L', "%10.2f", world->ess_archive[j] / nl);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD: ESS per locus */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
	      }
	    memset(stemp,0,sizeof(char)*(LINESIZE-1));
	  }
      }
    j = world->numpop2; //adjusting j to fit
    // accepted rate of mutation rate changes
    if(world->bayes->mu)
    {
      pretty_ua_push(HPDF_UA_ROLE_TR);
      pretty_ua_push(HPDF_UA_ROLE_TD);
      pretty_ua_begin_content(page);
      symbol_R(left_margin, page_height, 12, -1);
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* TD: symbol */
      pretty_ua_push(HPDF_UA_ROLE_TD);
      pretty_ua_begin_content(page);
      pdf_printf(200, page_height, 'L', "%5.5f",world->auto_archive[j]);
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* TD: autocorrelation */
      pretty_ua_push(HPDF_UA_ROLE_TD);
      pretty_ua_begin_content(page);
      pdf_printf(330, page_height, 'L', "%10.2f", world->ess_archive[j]);
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* TD: ESS sum */
      pretty_ua_push(HPDF_UA_ROLE_TD);
      pretty_ua_begin_content(page);
      pdf_printf(450, page_height, 'L', "%10.2f", world->ess_archive[j] / nl);
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* TD: ESS per locus */
      pretty_ua_pop(); /* TR */
      pdf_advance(&page_height);
    }
    if(world->species_model_size > 0)
      {
	for(j0=world->numpop2+world->bayes->mu;
	    j0<tc;
	    j0++)
	  {
	    if(shortcut(j0,world,&j))
	      {
		continue;
	      }
	    else
	      {
		species_fmt *s = get_which_species_model(j,world->species_model,world->species_model_size);
		frompop = s->from;
		topop = s->to;
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		if(j == s->paramindex_mu)
		  {
		    symbol_D(left_margin, page_height, 12, frompop+1, topop+1);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: symbol */
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    pdf_printf(200, page_height, 'L', "%5.5f",world->auto_archive[j]);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: autocorrelation */
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    pdf_printf(330, page_height, 'L', "%10.2f", world->ess_archive[j]);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: ESS sum */
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    pdf_printf(450, page_height, 'L', "%10.2f", world->ess_archive[j] / nl);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: ESS per locus */
		    pretty_ua_pop(); /* TR */
		    pdf_advance(&page_height);
		  }
		else
		  {
		    symbol_S(left_margin, page_height, 12, frompop+1, topop+1);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: symbol */
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    pdf_printf(200, page_height, 'L', "%5.5f",world->auto_archive[j]);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: autocorrelation */
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    pdf_printf(330, page_height, 'L', "%10.2f", world->ess_archive[j]);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: ESS sum */
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    pdf_printf(450, page_height, 'L', "%10.2f", world->ess_archive[j] / nl);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD: ESS per locus */
		    pretty_ua_pop(); /* TR */
		    pdf_advance(&page_height);
		  }
	      }
	  }
      }
    // accepted growth
    if(world->has_growth)
    {
        for (j1=tc; j1<tc+world->grownum; j1++)
        {
	  long d=j1-tc;
	  while (d < world->options->growpops_numalloc && world->options->growpops[d]==0)
	    d++;
	  pretty_ua_push(HPDF_UA_ROLE_TR);
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  symbol_Growth(left_margin, page_height, 12, d+1);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: symbol */
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  pdf_printf(200, page_height, 'L', "%5.5f",world->auto_archive[j1]);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: autocorrelation */
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  pdf_printf(330, page_height, 'L', "%10.2f", world->ess_archive[j1]);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: ESS sum */
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  pdf_printf(450, page_height, 'L', "%10.2f", world->ess_archive[j1] / nl);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: ESS per locus */
	  pretty_ua_pop(); /* TR */
	  pdf_advance(&page_height);
        }
    }
    // accepted ml-alpha
    if(world->has_mlalpha && world->tri_mlalpha != FIXED)
    {
        for (j1=tc+world->grownum; j1<tc+world->grownum+world->mlalphanum; j1++)
        {
	  long d=j1-tc;
	  while (d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
	    d++;
	  pretty_ua_push(HPDF_UA_ROLE_TR);
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  symbol_mlf(left_margin, page_height, 12, d+1);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: symbol */
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  pdf_printf(200, page_height, 'L', "%5.5f",world->auto_archive[j1]);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: autocorrelation */
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  pdf_printf(330, page_height, 'L', "%10.2f", world->ess_archive[j1]);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: ESS sum */
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  pdf_printf(450, page_height, 'L', "%10.2f", world->ess_archive[j1] / nl);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD: ESS per locus */
	  pretty_ua_pop(); /* TR */
	  pdf_advance(&page_height);
        }
    }
    // likelihood of trees: the genealogy slot follows all parameters
    // (collect_ess_values); j1 was the index left over from the loops
    // above, so the row repeated the last parameter's values
    j1 = world->numparam;
    // likelihood of trees
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(left_margin, page_height,"Genealogies");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: label */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf(200, page_height, 'L', "%5.5f",world->auto_archive[j1]);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: autocorrelation */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf(330, page_height, 'L', "%10.2f", world->ess_archive[j1]);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: ESS sum */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf(450, page_height, 'L', "%10.2f", world->ess_archive[j1] / nl);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: ESS per locus */
    pretty_ua_pop(); /* TR: Genealogies */
    pdf_advance(&page_height);
    pretty_ua_pop(); /* TABLE */

    myfree(stempo);
}


///
/// print out marginal likelihood calculated from thermodynamic integration, steppingstone sampling, and harmonic mean
void pdf_bayes_factor_header(world_fmt *world, option_fmt *options)
{
  (void) world;
  (void) options;
    char title[LINESIZE];
    double w;
    left_margin = 55;
    double page_width;
    mysnprintf(title,LINESIZE,"Log-Probability of the data given the model (marginal likelihood)");
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    
    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    
    pdf_advance(&page_height);
    pdf_advance(&page_height);
    /* one P for the intro prose */
    pretty_ua_push(HPDF_UA_ROLE_P);
    pretty_ua_begin_content(page);
    pdf_printf(left_margin, page_height, 'L', "Use this value for Bayes factor calculations:");
    pdf_advance(&page_height);
    pdf_printf(left_margin, page_height,'L', "BF = Exp[ ln(Prob(D | thisModel) - ln( Prob( D | otherModel)");
    pdf_advance(&page_height);
    pdf_printf(left_margin, page_height,'L', "or as LBF = 2 (ln(Prob(D | thisModel) - ln( Prob( D | otherModel))");
    pdf_advance(&page_height);
    pdf_printf(left_margin, page_height,'L', "shows the support for thisModel]");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* P */
    pdf_advance(&page_height);
    if (options->heating && options->adaptiveheat != NOTADAPTIVE)
      {   /* see the note in tables.c */
        pdf_advance(&page_height);
        pretty_ua_push(HPDF_UA_ROLE_P);
        pretty_ua_begin_content(page);
        pdf_printf(left_margin, page_height,'L', "NOTE: ADAPTIVE heating: TI and BTI integrate over the samples binned by their");
        pdf_advance(&page_height);
        pdf_printf(left_margin, page_height,'L', "temperature, SS is not available. A bias of a few log units can remain; for close");
        pdf_advance(&page_height);
        pdf_printf(left_margin, page_height,'L', "comparisons use static heating, e.g. heating=YES:1:{1.0,1.5,3.0,1000000.0}");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* P */
        pdf_advance(&page_height);
      }
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
}


void pdf_bayes_factor_rawscores_header(world_fmt *world, option_fmt *options)
{
  (void) world;
  (void) options;
    left_margin = 55;
    double page_width;
    page_width = (double) HPDF_Page_GetWidth(page);
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    /* TABLE stays open: pdf_bayes_factor_rawscores()/_minmax() add rows,
       pdf_bayes_factor_comment() pops it */
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(left_margin, page_height, "Locus");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: Locus */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(170, page_height, "TI(1a)");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: TI(1a) */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(270, page_height, "BTI(1b)");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: BTI(1b) */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(380, page_height, "SS(2)");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: SS(2) */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(495, page_height, "HS(3)");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: HS(3) */
    pretty_ua_pop(); /* TR: header */
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
}

void pdf_bayes_factor_rawscores(long locus, MYREAL rawtermo, MYREAL beziertermo, MYREAL ss, MYREAL harmo)
{

    double page_width;
    page_width = (double) HPDF_Page_GetWidth(page);
    if(locus == -2)   /* the joint multi-locus combination, under All */
    {
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf_right(left_margin+20, page_height,"Joint");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: label */
    }
    else if(locus<0)
    {
        pretty_ua_begin_artifact(page);
        pdf_draw_line(50, page_height,  page_width-50, page_height);
        pretty_ua_end_artifact(page);
        pdf_advance(&page_height);
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf_right(left_margin+20, page_height,"All  ");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: label */
    }
    else
    {
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf_right(left_margin+20, page_height,"%5li", locus+1);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: label */
    }
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf_right(200, page_height,"   %12.2f", rawtermo);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: TI */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf_right(303, page_height,"   %12.2f", beziertermo);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: BTI */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    if (isnan(ss))   /* adaptive heating: no stepping stones */
      pdf_printf_right(407, page_height,"   %12s", "n/a");
    else
      pdf_printf_right(407, page_height,"   %12.2f", ss);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: SS */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf_right(520, page_height,"   %12.2f", harmo);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: HS */
    pretty_ua_pop(); /* TR */
    pdf_advance(&page_height);
}
void pdf_bayes_factor_rawscores_minmax(int minmax, MYREAL rawtermo, MYREAL beziertermo, MYREAL ss, double harmo)
{
    double page_width;
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height,  page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    if (minmax<0)
      pdf_printf_right(left_margin+20, page_height,"Lowest");
    else
      pdf_printf_right(left_margin+20, page_height,"Highest");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: label */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf_right(200, page_height,"   %12.2f", rawtermo);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: TI */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf_right(303, page_height,"   %12.2f", beziertermo);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: BTI */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    if (isnan(ss))   /* adaptive heating: no stepping stones */
      pdf_printf_right(407, page_height,"   %12s", "n/a");
    else
      pdf_printf_right(407, page_height,"   %12.2f", ss);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: SS */
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf_right(520, page_height,"   %12.2f", harmo);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD: HS */
    pretty_ua_pop(); /* TR */
    pdf_advance(&page_height);
}

/*void pdf_bayes_factor_rawscores_harmo(long locus, MYREAL harmo)
{
    double page_width;
    page_width = HPDF_Page_GetWidth(page);
    if(locus < 0)
    {
        pdf_draw_line(50, page_height, page_width-50, page_height);
        pdf_advance(&page_height);
        pdf_printf_right(left_margin+20, page_height,"All  ");
    }
    else
        pdf_printf(left_margin, page_height,'R',"%5li", locus+1);
    pdf_draw_line(140, page_height, 150, page_height);
    pdf_draw_line(280, page_height, 290, page_height);
    pdf_printf_right(520, page_height,"   %20.2f", harmo);
    pdf_advance(&page_height);
    }*/

///
/// print out marginal likelihood calculated from thermodynamic integration, harmonic and arithmetic mean.
void
pdf_bayes_factor_comment(world_fmt *world,  MYREAL scaling_factor)
{
    left_margin = 55;
    //double page_width;
    //page_width = HPDF_Page_GetWidth(page);
    /* without heating there is no marginal likelihood page (tables.c);
       the legend would land on whatever page was drawn last */
    if (!world->options->heating)
        return;
    /* close the TABLE opened in pdf_bayes_factor_rawscores_header() */
    pretty_ua_pop(); /* TABLE */
    pdf_advance(&page_height);
    pretty_ua_push(HPDF_UA_ROLE_P);
    pretty_ua_begin_content(page);
    pdf_printf(left_margin, page_height,'L',"(1a) TI: Thermodynamic integration: log(Prob(D|Model)): Good approximation with many temperatures\n");
    pdf_advance(&page_height);
    pdf_printf(left_margin, page_height,'L',"(1b) BTI: Bezier-approximated Thermodynamic integration: when using few temperatures USE THIS!\n");
    pdf_advance(&page_height);
    pdf_printf(left_margin, page_height,'L',"(2)  SS: Steppingstone Sampling (Xie et al. 2011)\n");
    pdf_advance(&page_height);
    pdf_printf(left_margin, page_height,'L',"(3)  HS: Harmonic mean approximation: Overestimates the marginal likelihood, poor variance\n\n");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* P */
    pdf_advance(&page_height);
    pretty_ua_push(HPDF_UA_ROLE_P);
    pretty_ua_begin_content(page);
    switch(world->options->adaptiveheat)
    {
        case STANDARD:
            pdf_printf(left_margin, page_height,'L',"%s","Adaptive heating was ON: (1) integrates over the samples binned by temperature.");
            pdf_advance(&page_height);
            break;
        case BOUNDED:
            pdf_printf(left_margin, page_height,'L',"%s","Bounded adaptive heating was ON: (1) integrates over the samples binned by temperature.");
            pdf_advance(&page_height);
            break;
    }
    if(world->loci>1)
    {
        double jlogc, jerr;
        if (jc_joint_scaling(world, &jlogc, &jerr))
        {
            pdf_printf(left_margin, page_height, 'L',
                       "All: scaling factor %f, treating the parameters as independent of each other;",
                       scaling_factor);
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height, 'L',
                       "Joint: scaling factor %f (MC error %f) from the joint multi-locus combination",
                       jlogc, jerr);
            {
                double cess;
                if (jc_collapsed(world, &cess))
                {
                    pdf_advance(&page_height);
                    pdf_printf(left_margin, page_height, 'L',
                               "The Joint row is NOT reliable: the joint combination collapsed (median reweighting ESS %.0f).",
                               cess);
                }
            }
        }
        else
            pdf_printf(left_margin, page_height,'L',"[Scaling factor = %f]", scaling_factor);
    }
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* P */
    pdf_advance(&page_height);
    pdf_print_citation( "Marginal likelihood", world);
}

void pdf_burnin_stops(world_fmt *world, long maxreplicate)
{
    long z;
    double w;
    char title[LINESIZE];
    left_margin = 55;
    double page_width;
    mysnprintf(title,LINESIZE,"Stop of burnin-in phase due to convergence");
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);

    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);

    pdf_advance(&page_height);
    pdf_advance(&page_height);
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(left_margin, page_height, "Locus");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(120, page_height, "Replicate");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(210, page_height, "Steps");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(310, page_height, "Variance ratio (new/old variance)");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_pop(); /* TR: header */
    pdf_advance(&page_height);
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    for(z=0; z < world->loci * maxreplicate; z++)
    {
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf(left_margin, page_height,'L',"%5li", world->burnin_stops[z].locus);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: locus */
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf(120, page_height,'L',"%10li",world->burnin_stops[z].replicate);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: replicate */
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf(200, page_height,'L',"%10li", world->burnin_stops[z].stopstep);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: steps */
        /* ratio and (new/old) both belong to the one variance-ratio column */
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf(310, page_height,'L',"%f", world->burnin_stops[z].variance/world->burnin_stops[z].oldvariance);
        pdf_printf(390, page_height,'L',"(%f/%f)",world->burnin_stops[z].variance,
                   world->burnin_stops[z].oldvariance);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: variance ratio */
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height);
    }
    pretty_ua_pop(); /* TABLE */
    pdf_advance(&page_height);
    pdf_advance(&page_height);
}

///
/// the convergence table (convergence.c), as in the outfile
void pdf_print_convergence_table(world_fmt *world)
{
    static const double offset[CONV_COLS]={0.,33.,68.,186.,300.,354.};
    char cell[CONV_COLS][CONV_CELL];
    char title[]="Convergence of the chains of each locus";
    char line[LINESIZE];
    double page_width;
    double lx;
    long i, k;
    const long n = conv_rows(world);
    if (n == 0)
      return;
    left_margin = 55.0;
    lx = left_margin;
    pdf_print_section_title(&page_width, &page_height, title);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    pretty_ua_push(HPDF_UA_ROLE_P);
    pretty_ua_begin_content(page);
    for (i = 0; conv_note(i) != NULL; i++)
      {
        mysnprintf(line, LINESIZE, "%s", conv_note(i));
        pdf_print_contents_at(lx, page_height, line);
        pdf_advance(&page_height);
      }
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* P: note */
    if (conv_summary(world, line, sizeof(line)))
      {
        pretty_ua_push(HPDF_UA_ROLE_P);
        pretty_ua_begin_content(page);
        pdf_print_contents_at(lx, page_height, line);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* P: summary */
        pdf_advance(&page_height);
      }
    pdf_advance(&page_height);
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    for (k = 0; k < CONV_COLS; k++)
      {
        mysnprintf(line, LINESIZE, "%s", conv_column(k));
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        pretty_ua_begin_content(page);
        pdf_print_contents_at(lx + offset[k], page_height, line);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH */
      }
    pretty_ua_pop(); /* TR: header */
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    for (i = 0; i < n; i++)
      {
        if (!conv_row(world, i, cell))
          continue;
        pretty_ua_push(HPDF_UA_ROLE_TR);
        for (k = 0; k < CONV_COLS; k++)
          {
            pretty_ua_push(HPDF_UA_ROLE_TD);
            pretty_ua_begin_content(page);
            pdf_print_contents_at(lx + offset[k], page_height, cell[k]);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TD */
          }
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height);
      }
    pretty_ua_pop(); /* TABLE */
}

///
/// per-locus Gelman-Rubin table for the PDF (no-op if nothing computed)
void pdf_print_gelman_rubin_table(world_fmt *world)
{
    double offset[]={55.,220.,380.};
    double page_width;
    char title[]="Gelman-Rubin replicate-convergence statistic";
    char st[STRSIZE];
    long locus;
    long n = 0;
    double summean = 0.0;
    double maxmax = 0.0;
    double lx;
    if (world->convergence == NULL || world->convergence->locus_gelman_valid == NULL)
      return;
    for (locus = 0; locus < world->loci; locus++)
      if (world->convergence->locus_gelman_valid[locus])
        n++;
    if (n == 0)
      return;
    left_margin = 55.0;
    lx = left_margin;
    pdf_print_section_title(&page_width, &page_height, title);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    pretty_ua_push(HPDF_UA_ROLE_P);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(lx, page_height,
        "Values close to 1.0, especially < 1.2, indicate convergence; unreliable on very short runs.");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* P: interpretation note */
    pdf_advance(&page_height);
    pdf_advance(&page_height);
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, page_height, offset[0], "Locus");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, page_height, offset[1], "Mean sqrt(R)");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_line_element(lx, page_height, offset[2], "Maximum sqrt(R)");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_pop(); /* TR: header */
    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    for (locus = 0; locus < world->loci; locus++)
      {
        mysnprintf(st,STRSIZE,"%5li",locus+1);
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_print_line_element(lx, page_height, offset[0], st);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: locus */
        /* the valid/invalid branches are split per column cell */
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        if (world->convergence->locus_gelman_valid[locus])
          {
            summean += world->convergence->locus_gelmanmeanRall[locus];
            if (world->convergence->locus_gelmanmaxRall[locus] > maxmax)
              maxmax = world->convergence->locus_gelmanmaxRall[locus];
            pdf_print_line_element2(lx, page_height, offset[1], (double) world->convergence->locus_gelmanmeanRall[locus],8,6);
          }
        else
          {
            pdf_print_line_element(lx, page_height, offset[1], "-N-");
          }
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: mean sqrt(R) */
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        if (world->convergence->locus_gelman_valid[locus])
          {
            pdf_print_line_element2(lx, page_height, offset[2], (double) world->convergence->locus_gelmanmaxRall[locus],8,6);
          }
        else
          {
            pdf_print_line_element(lx, page_height, offset[2], "-N-");
          }
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: maximum sqrt(R) */
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height);
      }
    if (world->loci > 1)
      {
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_print_line_element(lx, page_height, offset[0], "  All");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: locus */
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_print_line_element2(lx, page_height, offset[1], summean / (double) n,8,6);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: mean sqrt(R) */
        pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_print_line_element2(lx, page_height, offset[2], maxmax,8,6);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD: maximum sqrt(R) */
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height);
      }
    pretty_ua_pop(); /* TABLE */
}

void pdf_print_stored_warnings(world_fmt *world)
{
    double w;
    char title[LINESIZE];
    left_margin = 55;
    double page_width;
    char *buffer;
    char *b;
    char *tmp;
    long i=0;
    long z=0;
    char *section;
    char paragraph[] = "This section reports potential problems with your run, but such \
reporting is often not very accurate. With many parameters in a \
multilocus analysis, it is common that some parameters for some \
loci will not be informative. These parameters then trigger suggestions \
to increase the prior range that are not sensible. Do not blindly \
follow the suggestions given. If some parameters are flagged, inspect \
the tables carefully and judge whether an action is required. Suppose \
you run a Bayesian inference with sequence data for macroscopic \
species. In that case, there is rarely the need to increase the \
prior for Theta beyond 0.1. If you use microsatellites data, it is \
rather common that your prior distribution for Theta should have a \
range from 0.0 to 100 or more. With many populations (>3), it is \
also very common that some migration routes are estimated poorly \
because the data contains little or no information for that route. \
Increasing the prior range will not help in such situations, but \
reducing the number of parameters may help.";
    section = (char *) mycalloc(LONGLINESIZE,sizeof(char));
    mysnprintf(title,LINESIZE,"Potential Problems");
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    
    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    
    pdf_advance(&page_height);
    pdf_advance(&page_height);
    pretty_ua_push(HPDF_UA_ROLE_SECT);
    pretty_ua_begin_content(page);
    //w = 0;
    while(paragraph[i]!='\0')
    {
        section[z]=paragraph[i];
        section[z+1] = '\0';
        z++;
        i++;
        w = (double) HPDF_Page_TextWidth(page, section);
        if(w >= page_width-110)
        {
            while(section[z-1]!=' ')
            {
                z--;
                i--;
            }
            section[z]='\0';
            pdf_printf_next(left_margin, &page_height,section);
            section[0]='\0';
            z=0;
        }
    }
    pdf_printf_next(left_margin, &page_height,section);
    pdf_advance(&page_height);
    pdf_advance(&page_height);
    if(world->warningsize > 0)
    {
      	size_t buflen=strlen(world->warning)+1;
        buffer = (char *) mycalloc(buflen,sizeof(char));
        mysnprintf(buffer,buflen,"%s",world->warning);
        b = buffer;
        tmp = strsep(&buffer,"\n");
        while(tmp!=NULL)
        {
            /* break long notes at a space, continuation lines indented */
            double indent = 0.0;
            char *rest = tmp;
            while (*rest != '\0')
            {
                size_t n = strlen(rest);
                char keep;
                for (;;)
                {
                    size_t m = n;
                    keep = rest[n];
                    rest[n] = '\0';
                    w = (double) HPDF_Page_TextWidth(page, rest);
                    rest[n] = keep;
                    if (w <= page_width - 110 - indent)
                        break;
                    while (m > 0 && rest[m-1] != ' ')
                        m--;
                    if (m <= 1)       /* one long word: print it whole */
                        break;
                    n = m - 1;        /* up to the space */
                }
                keep = rest[n];
                rest[n] = '\0';
                pdf_printf(left_margin + indent, page_height,'L',"%s",rest);
                pdf_advance(&page_height);
                rest[n] = keep;
                rest += n;
                while (*rest == ' ')
                    rest++;
                indent = 15.0;
            }
            if (*tmp == '\0')
                pdf_advance(&page_height);
            tmp = strsep(&buffer,"\n");
        }
        myfree(b);
    }
    else
    {
        pdf_printf(left_margin, page_height,'L',"No warning was recorded during the run");
    }
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* SECT */
    myfree(section);
}


///
/// fill and stroke bezier curve
void pdf_fill_stroke(double x1, double y1, double x2, double y2, double x3, double y3, double x4, double y4)
{
  HPDF_Page_MoveTo(page, (float) x1, (float) y1);
    HPDF_Page_CurveTo(page, (float) x2, (float) y2, (float) x3, (float) y3, (float) x4, (float) y4);
    HPDF_Page_FillStroke(page);
}

///
/// plot migrate logo
void pdf_migrate_logo(double x, double y, double stretch)
{
  HPDF_Page_MoveTo(page, (float) (x + stretch * 18.705982), (float) (y + stretch * 21.16717));
  HPDF_Page_CurveTo(page, (float)  (x + stretch * 18.705982),
		    (float) (y + stretch * 21.234596), (float) (x + stretch * 18.779981),(float) (y + stretch * 21.289254),
		    (float) (x + stretch * 18.871266), (float) (y + stretch * 21.289254));
  HPDF_Page_CurveTo(page, (float) (x + stretch * 18.962551),
		    (float) (y + stretch * 21.289254), (float) (x + stretch * 19.03655), (float) (y + stretch * 21.234596),
		    (float) (x + stretch * 19.03655), (float) (y + stretch * 21.167171));
  HPDF_Page_CurveTo(page, (float) (x + stretch * 19.03655),
		    (float) (y + stretch *  21.099745), (float) (x + stretch * 18.962551), (float) (y + stretch * 21.045087),
		    (float) (x + stretch * 18.871266), (float) (y + stretch * 21.045087));
  HPDF_Page_CurveTo(page, (float) (x + stretch * 18.779981),
		    (float) (y + stretch * 21.045087), (float) (x + stretch * 18.705982), (float) (y + stretch * 21.099745),
		    (float) (x + stretch * 18.705982), (float) (y + stretch * 21.167171));
    HPDF_Page_FillStroke(page);
}

void pdf_migrate_logo_lines(double x, double y, double stretch)
{
  HPDF_Page_MoveTo(page, (float) (x + stretch * 18.773599), (float) (y + stretch * 21.177612));
  HPDF_Page_LineTo(page, (float) (x + stretch * 18.773599), (float) (y + stretch * 20.997156));
  HPDF_Page_LineTo(page, (float) (x + stretch * 18.882535), (float) (y + stretch * 20.997156));
  HPDF_Page_LineTo(page, (float) (x + stretch * 18.882861), (float) (y + stretch * 21.177612));
  HPDF_Page_Stroke(page);
  HPDF_Page_MoveTo(page, (float) (x + stretch * 18.979539),  (float) (y + stretch * 21.177612));
  HPDF_Page_LineTo(page, (float) (x + stretch * 18.980202),  (float) (y + stretch * 20.948318));
    HPDF_Page_LineTo(page, (float) (x + stretch * 19.104166),  (float) (y + stretch * 20.948318));
    HPDF_Page_LineTo(page, (float) (x + stretch * 19.10341 ),  (float) (y + stretch * 21.177612));
    HPDF_Page_Stroke(page);
    HPDF_Page_MoveTo(page, (float) (x + stretch * 19.213683),  (float) (y + stretch * 21.177612));
    HPDF_Page_LineTo(page, (float) (x + stretch * 19.213103),  (float) (y + stretch * 20.891974));
    HPDF_Page_LineTo(page, (float) (x + stretch * 19.045865),  (float) (y + stretch * 20.891974));
    HPDF_Page_LineTo(page, (float) (x + stretch * 19.045865),  (float) (y + stretch * 20.948318));
    HPDF_Page_Stroke(page);					
    HPDF_Page_MoveTo(page, (float) (x + stretch * 19.318285),  (float) ( y + stretch * 21.177612));
    HPDF_Page_LineTo(page, (float) (x + stretch * 19.318285),  (float) ( y + stretch * 20.809329));
    HPDF_Page_LineTo(page, (float) (x + stretch * 19.132266),  (float) ( y + stretch * 20.809329));
    HPDF_Page_LineTo(page, (float) (x + stretch * 19.132521),  (float) ( y + stretch * 20.890561));
    HPDF_Page_Stroke(page);					
    HPDF_Page_MoveTo(page, (float) (x + stretch * 19.228543),  (float) (y + stretch * 20.645554));
    HPDF_Page_LineTo(page, (float) (x + stretch * 19.229199),  (float) (y + stretch * 20.808985));
    HPDF_Page_Stroke(page);					
    HPDF_Page_MoveTo(page, (float) (x + stretch * 18.829904),  (float) (y + stretch * 20.647076));
    HPDF_Page_LineTo(page, (float) (x + stretch * 18.829904),  (float) (y + stretch * 20.996422));
    HPDF_Page_Stroke(page);
    
}

///
/// print time stamp in pdf
void pdf_print_time(double startx, double *pageheight, char text[])
{
    char nowstr[LINESIZE];
    get_time(nowstr, "%c");
    if (nowstr[0] != '\0')
        pdf_printf(startx, *pageheight, 'L',"%s %s", text, nowstr);
    pdf_advance(pageheight);
}

///
/// prints time stamp for end of run needs pretty.c-global variables firstpage and timestampy/// to successfully print timestamp, compare to call of pdf_print_time() function.
void pdf_print_end_time(double *mypage_height)
{
  (void) mypage_height;
    HPDF_Page thispage = firstpage;
    char nowstr[LINESIZE];
    char *title;
    time_t endseconds;
    char runtime[LINESIZE];
    title = (char *) mycalloc(LINESIZE,sizeof(char));
    
    get_time(nowstr, "%c");
    endseconds = time(0);
    get_runtime(runtime,startseconds,endseconds);
    mysnprintf(title,LINESIZE,"Program finished at %s [%s]", nowstr, runtime);
    
    if (nowstr[0] != '\0')
    {
        HPDF_Page_SetFontAndSize (thispage, helv, 12.0);
        pretty_ua_push(HPDF_UA_ROLE_P);
        pretty_ua_begin_content(thispage);
        HPDF_Page_BeginText(thispage);
	HPDF_Page_TextOut(thispage, 55., (float) timestampy, title);
        HPDF_Page_EndText(thispage);
        pretty_ua_end_content(thispage);
        pretty_ua_pop(); /* P */
    }
    myfree(title);
}

///
/// add a new page and set the master title
void pdf_title(char *title, double page_width)
{
  double ph = page_height;
    double w;
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, ph - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop();
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, ph - 126, page_width-50, ph - 126);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    page_height -= 126.0;
}

void find_posterior_min_max(double *minval, double *maxval, long start, long stop, bayes_fmt *bayes, long locus)
{
    long j, pa0,pa;
    long numbins  = 0;
    long *bins = bayes->histogram[locus].bins;
    double *results = bayes->histogram[locus].results;
    MYREAL *mini = bayes->histogram[locus].minima;
    MYREAL *maxi = bayes->histogram[locus].maxima;
    double p01, p99, mm;
    double val;
    long pos01, pos99, posmm;
    // set all parameter print maxima to the same value for theta and M
    *minval  = (double) HUGE;
    *maxval  = 0.;
    for(pa=0;pa < start; pa++)
        numbins += bins[pa];
    for(pa0=start; pa0 < stop; pa0++)
    {
        // if custom migration matrix is set to zero
        // continue
        //if(strchr("0c",bayes->custm2[pa]))
        //continue;
        if(bayes->map[pa0][1] == INVALID)
	  continue;
        else
            pa = bayes->map[pa0][1];
        for(j=0;j < pa; j++)
            numbins += bins[j];
        findmoments(&results[numbins],bins[pa],&p01,&pos01,&p99,&pos99,&mm,&posmm);
        if(mini[pa] < *minval)
	  *minval = (double) mini[pa];
        val = (double) (pos99 * (maxi[pa]-mini[pa])/bins[pa]);
        if(val> *maxval)
            *maxval = val;
        //      numbins += bins[pa];
    }
}


void pdf_pretty_histogram(long pa, long rpa,long numbins, double * results, long stride, char * set50,
                          char * set95, long * bins, double delta, MYREAL * mini, MYREAL * maxi,
                          double lx, double ly, world_fmt *world, double themin, double themax)
{
  (void) stride;
    bayes_fmt *bayes = world->bayes;
    long p99bins;
    double minival;
    double maxival;
    //printf("%li -------@@\n",pa);
    if (mini==NULL)
        minival = themin;
    else
      minival = (double) mini[rpa];
    if (maxi==NULL)
        maxival = themax;
    else
      maxival = (double) maxi[rpa];
    long nbhere = bins[rpa];
    double *hv = NULL;   /* the drawn heights: results, or for log bins their densities */
    if (bayes->logbin[rpa] > 0.0 && minival > 0.0 && maxival > minival)
      {   /* LOGUNIFORM prior: the bins are uniform in log(parameter), so the
             histogram is drawn on a log10 axis, starting at the decade below
             the first non-empty bin (a wide prior otherwise leaves most of
             the axis empty) */
        long f = 0;
        while (f < bins[rpa] - 1 && results[numbins + f] <= 0.0)
          f++;
        const double dec = pow (10.0, floor (log10 (bayes_hist_lower (bayes, rpa, minival, f)) + 1e-9));
        long f2 = bayes_hist_bin (bayes, rpa, minival, dec);
        if (f2 < 0)
          f2 = 0;
        if (f2 > f)
          f2 = f;
        {   /* draw the density per unit of the parameter (mass / bin width),
               the density the table's mode and HPD intervals come from
               (calc_hpd_credibility()); the bin masses are the density of
               log(parameter), whose peak lies to the right of the mode */
          const MYREAL m0 = (mini == NULL) ? (MYREAL) themin : mini[rpa];
          double sum = 0.0;
          long i;
          hv = (double *) mycalloc ((size_t) bins[rpa] + 1, sizeof (double));
          for (i = 0; i < bins[rpa] - f2; i++)
            {
              hv[i] = results[numbins + f2 + i] / (double) bayes_hist_width (bayes, rpa, m0, f2 + i);
              sum += hv[i];
            }
          if (sum > 0.0)
            for (i = 0; i < bins[rpa] - f2; i++)
              hv[i] /= sum;
        }
        minival = bayes_hist_lower (bayes, rpa, minival, f2);
        numbins += f2;
        nbhere -= f2;
        minival = log10 (minival);
        maxival = log10 (maxival);
        delta = bayes->deltahist[rpa] / log (10.0);
        themin = themin > 0.0 ? log10 (themin) : minival;
        themax = themax > 0.0 ? log10 (themax) : maxival;
        pdf_print_contents_at (lx + 120, ly - 25, "(log scale)");
        pdf_hist_logaxis = TRUE;
      }
    else if (bayes->prettyhist == PRETTY_P99 || bayes->prettyhist == PRETTY_P100)
      {   /* start the axis at the first bin with mass (2 bins margin), as the
             right end already stops at the mass; the axis used to start at
             the prior minimum, which for a wide two-sided prior (growth in
             [-1000, 1000]) left the posterior squeezed at one side */
        double hmax = 0.0;
        long f = 0;
        for (f = 0; f < nbhere; f++)
          if (results[numbins + f] > hmax)
            hmax = results[numbins + f];
        f = 0;
        while (f < nbhere - 1 && results[numbins + f] <= 1e-3 * hmax)
          f++;
        f = f > 2 ? f - 2 : 0;
        numbins += f;
        nbhere -= f;
        minival += (double) f * delta;
      }
    switch(bayes->prettyhist)
    {
        case PRETTY_MAX:
            pdf_histogram( hv != NULL ? hv : &results[numbins],&set50[numbins], &set95[numbins],
                          nbhere,(double) delta, (double) minival, (double) maxival,
                          lx,ly,187,116, FALSE, &world->bayes->priors[numbins]);
            break;
        case PRETTY_P99:
            pdf_histogram( hv != NULL ? hv : &results[numbins],&set50[numbins], &set95[numbins],
                          nbhere,(double) delta, (double) minival, -9999,
                          lx,ly,187,116, FALSE, &world->bayes->priors[numbins]);
            break;
        case PRETTY_P99MAX:
            p99bins = (long)((themax-themin)/(double)delta);
            pdf_histogram( hv != NULL ? hv : &results[numbins],&set50[numbins], &set95[numbins],
                          p99bins,(double) delta, themin, themax,
                          lx,ly,187,116, FALSE, &world->bayes->priors[numbins]);
            break;
        case PRETTY_P100:
        default:
            pdf_histogram( hv != NULL ? hv : &results[numbins],&set50[numbins], &set95[numbins],
                          nbhere,(double) delta, (double) minival, -999,
                          lx,ly,187,116, FALSE, &world->bayes->priors[numbins]);
            break;
    }
    pdf_hist_logaxis = FALSE;
    if (hv != NULL)
      myfree (hv);
}


void pdf_advance_hist(long numpop, long *z, double *lx, double *ly)
{
    if((*z)++ % 2 == 0 && numpop > 1)
    {
        *lx = 350;
        *ly = page_height - 190;
    }
    else
    {
        *lx = 100;
        page_height -= 180;
        if(page_height-50 < 180)
        {
            pdf_new_page("");
            page_height = (double) HPDF_Page_GetHeight(page) - 10.0;
        }
        *ly = page_height - 190.0;
    }
}

///
/// plot posterior distribution, returns page_height
/// 
double pdf_loci_histogram(world_fmt *world)
{
    long locus         = world->loci > 1 ? world->loci : 0;
    return pdf_locus_histogram(world,locus);
}

/// plots posterior for a single locus
double pdf_locus_histogram(world_fmt *world, long locus)
{
    bayes_fmt * bayes  = world->bayes;
    const long numpop  = world->numpop;
    const long numpop2 = world->numpop2;
    const long np2x    = world->numparamcumvec[RATEPRIOR];
    const long /*np2xx*/ nps   = world->numparamcumvec[SPLITSTDPRIOR];
    const long /*np2xxx*/ npg  = world->numparamcumvec[GROWTHPRIOR];
    const long numparam= world->numparam;
    long z             = 0;
    long numbins       = 0;
    long numbinsall    = 0;
    //long p99bins       = 0;
    long *bins         = bayes->histogram[locus].bins;
    long frompop;
    long topop;
    long pa0, pa=0;
    long rpa;
    //long i;
    double themin       = 0;
    double themax       = 0;
    double thetamin     = (double) HUGE;
    double migmin       = (double) HUGE;
    double ratemin      = (double) HUGE;
    double specmin      = (double) HUGE;
    double thetamax     = 0;
    double migmax       = 0;
    double ratemax      = 0;
    double specmax      = 0;
    double growthmin    = (double) HUGE;
    double growthmax    = (double) -HUGE; 
    double mlalphamin    = (double) 1.0;
    double mlalphamax    = (double) 0.0; 
    //double mlfmin    = (double) 0.4;
    //double mlfmax    = (double) 1.0; 
    page_height  = (double) HPDF_Page_GetHeight(page);
    double page_width   = (double) HPDF_Page_GetWidth(page);
    double lx;
    double ly;
    
    char *set50        = bayes->histogram[locus].set50;
    char *set95        = bayes->histogram[locus].set95;
    char title[STRSIZE];
    MYREAL meanmu      = 0.0;
    MYREAL mu          = 0.0;
    long lmu         = 0;
    long l;
    double delta;
    double *results     = bayes->histogram[locus].results;
    MYREAL *mini       = bayes->histogram[locus].minima;
    MYREAL *maxi       = bayes->histogram[locus].maxima;
    
    // set the title of the section
    if (locus < world->loci)
      mysnprintf(title,STRSIZE,"%s %li","Bayesian Analysis: Posterior distribution for locus",locus + 1);
    else
      mysnprintf(title,STRSIZE,"%s","Bayesian Analysis: Posterior distribution over all loci");

    pdf_title(title, page_width);
    
    switch(bayes->prettyhist)
    {
    case PRETTY_MAX:
    case PRETTY_P99:
    case PRETTY_P100:
      break;
    default:
      find_posterior_min_max(&thetamin, &thetamax, 0, numpop, bayes, locus);
      find_posterior_min_max(&migmin, &migmax, numpop, numpop2, bayes, locus);
      if (world->has_speciation)
	find_posterior_min_max(&specmin, &specmax, np2x, nps, bayes, locus);
      if(world->has_growth)
	find_posterior_min_max(&growthmin, &growthmax, nps, npg, bayes, locus);
      if(world->has_mlalpha && world->tri_mlalpha != FIXED)
	find_posterior_min_max(&mlalphamin, &mlalphamax, npg, numparam, bayes, locus);
      if(bayes->mu)
	{
	  find_posterior_min_max(&ratemin, &ratemax, numpop2, np2x, bayes, locus);
	}
    }
    if (bayes->mu && locus == world->loci)
      { 
	if(world->loci>1)
	  {
	    meanmu = 0.;
	    for(l=0;l<world->loci;l++)
	      {
		meanmu += world->options->meanmu[l];
	      }
	    meanmu /= world->loci;
	    if (meanmu < SMALL_VALUE)
	      meanmu = 10e-8;
	    lmu = (long) (floor( log10(bayes->histogram[locus].modes[numpop2] * meanmu)));
	    mu = meanmu * pow(10. , -lmu);
	  }
	else
	  {
	    lmu = (long) (floor( log10(bayes->histogram[locus].modes[numpop2] * world->options->meanmu[0])));
	    mu = world->options->meanmu[0] * pow(10., -lmu);
	  }
	ratemin = (double) (ratemin * mu);
	ratemax = (double) (ratemax * mu);
      }
    lx = 100;
    ly = page_height - 190;
    numbinsall = 0;
    for(pa0=0; pa0 < numparam; pa0++)
    {
      if(shortcut(pa0,world,&pa))
	{
	  continue;
	}
      if(pa < pa0)
	continue; // does not print multiple copies for 'm' and 's'
      rpa=pa;
      numbins = numbinsall;
      numbinsall += bins[rpa];
      /* one Figure per parameter histogram, as in codex */
      pretty_ua_push(HPDF_UA_ROLE_FIGURE);
      pretty_ua_set_alt_text("Posterior density histogram for one model "
              "parameter (see the adjacent symbol for which one), with "
              "the 50% and 95% credible-set bins shaded darker.");
      pretty_ua_begin_content(page);
      if(rpa<numpop)
	    {
	      pdf_print_contents_at(lx-30,ly+125, "Freq");
	      symbol_Theta(lx+80, ly-25, 12, pa0+1);//frompop+1);
	      themin = thetamin;
	      themax = thetamax;
	    }
      else if (rpa < numpop2)
	    {
	      m2mm(pa0, numpop, &frompop, &topop);
	      pdf_print_contents_at(lx-30,ly+125, "Freq");
	      symbol_M(lx+80, ly-25, 12, frompop+1, topop+1, world->options->usem);
	      themin = migmin;
	      themax = migmax;
            }
      else if (bayes->mu && rpa==numpop2)
            {
	      pdf_print_contents_at(lx-30,ly+125, "Freq");
	      symbol_R(lx+80, ly-25, 12, lmu);
	      themin = ratemin;
	      themax = ratemax;
            }
      else if (world->has_speciation && rpa < nps)
	    {
	      species_fmt * s = get_which_species_model(pa,world->species_model,world->species_model_size);
	      frompop = s->from;
	      topop   = s->to;
	      if(pa == s->paramindex_mu)
		{
		  themin = (double) s->min;
		  themax = (double) s->max;
		  pdf_print_contents_at(lx-30,ly+125, "Freq");
		  symbol_D(lx+80, ly-25, 12, frompop+1, topop+1);
		}
	      else
		{
		  pdf_print_contents_at(lx-30,ly+125, "Freq");
		  symbol_S(lx+80, ly-25, 12, frompop+1, topop+1);
		  themin = (double) s->sigmamin;
		  themax = (double) s->sigmamax;
		}	
	    }
      else if (world->has_growth && rpa < npg)
	{
	  long d=rpa-nps;
	  while (d < world->options->growpops_numalloc && world->options->growpops[d]==0)
	    d++;
	  pdf_print_contents_at(lx-30,ly+125, "Freq");
	  symbol_Growth(lx+80, ly-25, 12, d+1);
	  themin = growthmin;
	  themax = growthmax;
	}
      else if (world->has_mlalpha && rpa < numparam && world->tri_mlalpha != FIXED) 
	{
	  long d=rpa-npg;
	  while (d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
	    d++;
	  pdf_print_contents_at(lx-30,ly+125, "Freq");
	  symbol_mlf(lx+80, ly-25, 12, d+1);
	  themin = mlalphamin;
	  themax = mlalphamax;
	}
    	delta = (double) (maxi[rpa] - mini[rpa])/bins[rpa];
	if (bayes->mu && rpa == numpop2)
	  delta = (double) (delta * mu);
	pdf_pretty_histogram(pa, rpa, numbins, results, 0, set50,
			     set95, bins, delta, mini, maxi,
			     lx, ly, world, themin, themax);
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* FIGURE */
	pdf_advance_hist(world->numpop, &z, &lx, &ly);
    }
    return page_height;
}

///
/// prints right-adjusted text, based on margin-width x and stay on the line
void pdf_printf_right(double x, double y, char string[],...)
{
    //    double     page_width = HPDF_Page_GetWidth(page);
    double w;
    char message[LINESIZE];
	char fp[LINESIZE];
	va_list args;
    va_start (args, string);
    vsnprintf (message, LINESIZE, string, args);
    va_end (args);
    mysnprintf(fp,LINESIZE,"%s",message);
    w = (double) HPDF_Page_TextWidth(page, fp);
    pdf_print_contents_at(/*page_width-*/x-w, y, fp);
}


///
/// prints right-adjusted text, based on margin-width x and jumps to next line
void pdf_printf_right_next(double x, double *y, char string[],...)
{
  double page_width = (double) HPDF_Page_GetWidth(page);
    double w;
    char message[LINESIZE];
    char fp[LINESIZE];
    va_list args;
    va_start (args, string);
    vsnprintf (message, LINESIZE, string, args);
    va_end (args);
    mysnprintf(fp,LINESIZE,"%s",message);
    w = (double) HPDF_Page_TextWidth(page, fp);
    pdf_print_contents_at(page_width-x-w, *y, fp);
    pdf_advance(y);
}

///
/// prints right-aligned mutable text. Like vprintf
void pdf_printf_ralign(double rx, double y, char string[], ...)
{
    double w;
    char message[LINESIZE];
	char fp[LINESIZE];
	va_list args;
    va_start (args, string);
    vsnprintf (message, LINESIZE, string, args);
    va_end (args);
	mysnprintf(fp,LINESIZE,"%s",message);
    w = (double) HPDF_Page_TextWidth(page, fp);
    pdf_print_contents_at(rx-w, y, fp);
}



///
/// Prints mutable char; like putc.
void pdf_putc(double *x, double *y, double leftborder, double rightborder, char message)
{
    char fp[STRSIZE];
    double w;
    
    mysnprintf(fp,STRSIZE,"%c",message);
    fp[1]='\0';
    w = (double) HPDF_Page_TextWidth(page, fp);
    if(*x + w >= rightborder)
    {
        pdf_advance(y);
        *x = leftborder;
    }
    pdf_print_contents_at(*x, *y, fp);
    *x += w;
}

///
/// Prints aligned text mutable text; like vprintf.
/// The align parameter defines the alignment of the coordinate
/// when align = 'L' it is left aligned, 'C' center aligned, and 'R' rightaligned
void pdf_printf(double x, double y, char align, char string[], ...)
{
    
    char message[LINESIZE];
    char fp[LINESIZE];
    double w;
    va_list args;
    
    va_start (args, string);
    vsnprintf (message, LINESIZE, string, args);
    va_end (args);
    
    mysnprintf(fp,LINESIZE,"%s",message);
    
    w = (double) HPDF_Page_TextWidth(page, fp);
    switch(align)
    {
        case 'C':
            w /= 2.;
            break;
        case 'R':
            break;
        case 'L':
        default:
            w = 0.;
            break;
    }
    pdf_print_contents_at(x+w, y, fp);
}


///
/// prints mutable text and advances to next line.
void pdf_printf_next(double x, double *y, char string[], ...)
{
    char message[LINESIZE];
	char fp[LINESIZE];
	va_list args;
    va_start (args, string);
    vsnprintf (message, LINESIZE, string, args);
    va_end (args);
	mysnprintf(fp,LINESIZE,"%s",message);
    pdf_print_contents_at(x, *y, fp);
    pdf_advance(y);
}

///
/// prints mutable text at x,y and changes x and y when reaching end of line
void pdf_printf_cell(double *x, double *y, double width, char string[], ...)
{
    char message[LINESIZE];
    char fp[LINESIZE];
    double w;
    //double ww;
    va_list args;
    
    va_start (args, string);
    vsnprintf (message, LINESIZE, string, args);
    va_end (args);
    mysnprintf(fp,LINESIZE,"%s",message);
    w = (double) HPDF_Page_TextWidth(page, fp);
    if((w + *x) >=  width)
    {
        *x = 55;
        pdf_advance(y);
    }
    pdf_print_contents_at(*x, *y, fp);
    *x += w+5;
}

void    pdf_print_connection_table (world_fmt * world, option_fmt *options, data_fmt * data)
{
    const double offset = 20;
    long i;
    long j;
    long z;
    double right_margin = (double) HPDF_Page_GetWidth(page) - 2.0*55.0 - offset;
    left_margin = 55;
    double left_margin2 = 60;
    double lx = left_margin + 105;
    pdf_advance(&page_height);
    pdf_printf_next(left_margin, &page_height,   "Connection matrix:");
    pdf_printf_next (left_margin2, &page_height, "m = average (average over a group of Thetas or M,");
    pdf_printf_next (left_margin2, &page_height, "s = symmetric migration M, S = symmetric 4Nm,");
    pdf_printf_next (left_margin2, &page_height, "0 = zero, and not estimated,");
    pdf_printf_next (left_margin2, &page_height, "* = migration free to vary, Thetas are on diagonal");
    pdf_printf_next (left_margin2, &page_height, "d = row population split off column population, D = split and then migration");

    pdf_advance(&page_height);
    /* PDF/UA: heading and legend stay in pdf_print_options()' Sect span;
       the matrix gets its own Table, so suspend that span meanwhile */
    pretty_ua_suspend_content_same_page(page);
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
    pretty_ua_begin_content(page);
    pdf_printf (left_margin, page_height, 'L', "Population");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: corner cell */
    for (i = 0; i < data->numpop; i++)
    {
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        pretty_ua_begin_content(page);
        pdf_printf (lx, page_height, 'L', "%3li", options->newpops[i]);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: column header */
        lx += offset;
        if(lx > right_margin)
        {
            lx = left_margin + 110;
            pdf_advance(&page_height);
        }
    }
    pretty_ua_pop(); /* TR: header row */
    //xcode lx = left_margin + 110;
    for (i = 0; i < data->numpop; i++)
    {
        lx = left_margin + 110;
        pdf_advance(&page_height);
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
        pretty_ua_begin_content(page);
        pdf_printf (left_margin, page_height, 'L', "%3li %-15.15s",options->newpops[i],  data->popnames[i]);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: row header */
        for (j = 0; j < data->numpop; j++)
        {
	  //z = mm2m(options->newpops[j]-1,options->newpops[i]-1,world->numpop);
	  z = world->numpop * (options->newpops[i]-1) + (options->newpops[j]-1);
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  pdf_printf(lx, page_height, 'L', " %c", world->options->custm[z]);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD */
	  lx += offset;
	  if(lx > right_margin)
            {
	      lx = left_margin + 90;
	      pdf_advance(&page_height);
            }
        }
        pretty_ua_pop(); /* TR: data row */
    }
    pretty_ua_pop(); /* TABLE */
    pretty_ua_resume_content_same_page(page);
    if (world->has_growth) //!(world->options->growpops[0] == 0 && world->options->growpops_numalloc==1))
      {
	pdf_advance(&page_height);
	for (i = 0; i < data->numpop; i++)
	  {
	    lx = left_margin + 110;
	    pdf_advance(&page_height);
	    pdf_printf (left_margin, page_height, 'L', "%3li %-15.15s",options->newpops[i],  data->popnames[i]);
	    pdf_printf(lx, page_height, 'L', "%s", (world->options->growpops[options->newpops[i]-1]>0) ?  "growing/shrinking" : "constant size");
	  }
      }
    pdf_advance(&page_height);
}


///
/// prints order of parameters for PDF output file
void pdf_print_param_order(world_fmt *world)
{
    left_margin = 60;
    long pa;
    long pa0;
    long z=1;
    long numpop = world->numpop;
    long numpop2 = world->numpop2;
    long frompop, topop;
    long frompop2, topop2;
    char *custm2 = world->options->custm2;
    boolean usem = world->options->usem;
    //bayes_fmt *bayes = world->bayes;
    long nps = world->numparamcumvec[SPLITSTDPRIOR];
    long npg = world->numparamcumvec[GROWTHPRIOR];
    long numparam = world->numparam;//world->numpop2 + world->bayes->mu + world->species_model_size * 2;
    boolean li_closed;
    pdf_advance(&page_height);
    pdf_printf_next(left_margin, &page_height,"Order of parameters:");
    /* PDF/UA: numbered list; suspend pdf_print_options()' Sect span */
    pretty_ua_suspend_content_same_page(page);
    pretty_ua_push(HPDF_UA_ROLE_L);
    //  fprintf(bayesfile,"# Parameter-number Parameter\n");
    for(pa0=0;pa0<numparam;pa0++)
    {
      if(shortcut(pa0,world,&pa))
	{
	  continue;
	}
      pretty_ua_push(HPDF_UA_ROLE_LI);
      pretty_ua_begin_content(page);
      li_closed = FALSE;
      if(pa0 < numpop)
	{
	  if((pa0 == pa) && (custm2[pa0] == '*'))
	    {
	      pdf_printf(left_margin, page_height,'L',"%4li ",z++);
	      symbol_Theta(left_margin+80, page_height,12,pa0+1);
	      pdf_printf(left_margin+230, page_height,'L',"<displayed>");
	    }
	  else  /*theta option other than **/
	    {
	      pdf_printf(left_margin, page_height,'L',"%4li ",z++);
	      symbol_Theta(left_margin+80, page_height,12,pa0+1);
	      pdf_printf(left_margin+120, page_height,'L'," = ");
	      symbol_Theta(left_margin+150, page_height,12,pa+1);
	      pdf_printf(left_margin+190, page_height,'L',"[%c]",custm2[pa0]);
	      if(pa==pa0)
		pdf_printf(left_margin+230, page_height,'L',"<displayed>");
	    }
	}
      else /*migration or rate option or speciation or growth or ml-alpha*/
	{
	  // do we estimate mutation rate changes?
	  if(world->bayes->mu && pa0==numpop2)
	    {
	      pdf_printf(left_margin, page_height,'L',"%4li ",z++);
	      pdf_printf(left_margin+80, page_height,'L', "Rate");
	      pdf_printf(left_margin+230, page_height,'L',"<displayed>");
	    }
	  else /*migration*/
	    {
	      if(pa0<numpop2)
		{
		  m2mm(pa0,numpop,&frompop,&topop);
		  if((pa0==pa) && (custm2[pa0]=='*'))
		    {
		      if(usem)
			{
			  pdf_printf(left_margin, page_height,'L',"%4li ",z++);
			  symbol_M(left_margin+80, page_height,12,frompop+1,topop+1,TRUE);
			  pdf_printf(left_margin+230, page_height,'L',"<displayed>");
			}
		      else
			{
			  pdf_printf(left_margin, page_height,'L',"%4li ",z++);
			  symbol_M(left_margin+80, page_height,12,frompop+1,topop+1,FALSE);
			  pdf_printf(left_margin+120, page_height,'L'," = ");
			  symbol_Theta(left_margin+150, page_height,12,topop+1);
			  symbol_M(left_margin+190, page_height,12,frompop+1,topop+1,TRUE);
			  pdf_printf(left_margin+230, page_height,'L',"<displayed>");
			}
		    }
		  else /* migration option other than * */
		    {
		      m2mm(pa,numpop,&frompop2,&topop2);
		      if(usem)
			{
			  pdf_printf(left_margin, page_height,'L',"%4li ",z++);
			  symbol_M(left_margin+80, page_height,12,frompop+1,topop+1,TRUE);
			  pdf_printf(left_margin+120, page_height,'L'," = ");
			  symbol_M(left_margin+150, page_height,12,frompop2+1,topop2+1,TRUE);
			  pdf_printf(left_margin+190, page_height,'L',"[%c]",custm2[pa0]);
			  if(pa==pa0)
			    pdf_printf(left_margin+230, page_height,'L',"<displayed>");
			}
		      else
			{
			  symbol_M(left_margin+80, page_height,12,frompop+1,topop+1,FALSE);
			  pdf_printf(left_margin+120, page_height,'L'," = ");
			  symbol_Theta(left_margin+150, page_height,12,topop+1);
			  symbol_M(left_margin+190, page_height,12,frompop+1,topop+1,TRUE);
			  pdf_printf(left_margin+240, page_height,'L'," = ");
			  symbol_M(left_margin+290, page_height,12,frompop2+1,topop2+1,FALSE);
			  pdf_printf(left_margin+330, page_height,'L'," = ");
			  symbol_Theta(left_margin+350, page_height,12,topop2+1);
			  symbol_M(left_margin+390, page_height,12,frompop2+1,topop2+1,TRUE);
			  pdf_printf(left_margin+430, page_height,'L',"[%c]",custm2[pa0]);
			  if(pa==pa0)
			    pdf_printf(left_margin+460, page_height,'L',"<displayed>");
			  
			}
		    }
		}
	      else  /*has speciation or growth*/
		{
		  if (world->has_speciation && pa < nps)
		    {
		      species_fmt * s = get_which_species_model(pa, world->species_model, world->species_model_size);
		      frompop = s->from;
		      topop = s->to;
		      pdf_printf(left_margin, page_height,'L',"%4li ",z++);
		      if(pa == s->paramindex_mu)
			{
			  symbol_D(left_margin+80, page_height,12,frompop+1,topop+1);
			  pdf_printf(left_margin+230, page_height,'L',"<displayed>");
			}
		      else
			{
			  symbol_S(left_margin+80, page_height,12,frompop+1,topop+1);
			  pdf_printf(left_margin+230, page_height,'L',"<displayed>");
			}
		      /* this branch advances itself: close the LI first */
		      pretty_ua_end_content(page);
		      pretty_ua_pop(); /* LI */
		      li_closed = TRUE;
		    }
		  else
		    {
		      if (world->has_growth && pa < npg)
			{
			  pdf_printf(left_margin, page_height,'L',"%4li ",z++);
			  long d=pa-nps;
			  while (d < world->options->growpops_numalloc && world->options->growpops[d]==0)
			    d++;
			  symbol_Growth(left_margin+80, page_height, 12, d+1);
			  pdf_printf(left_margin+230, page_height,'L',"<displayed>");
			}
		      else // ml-alpha
			{
			  if (world->has_mlalpha && pa < numparam && world->tri_mlalpha != FIXED)
			  pdf_printf(left_margin, page_height,'L',"%4li ",z++);
			  long d=pa-npg;
			  while (d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
			    d++;
			  symbol_mlf(left_margin+80, page_height, 12, d+1);
			  pdf_printf(left_margin+230, page_height,'L',"<displayed>");
			}

		    }
		}
	    }
	}
      if (!li_closed)
	{
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* LI */
	}
      pdf_advance(&page_height);
    }
    pretty_ua_pop(); /* L */
    pretty_ua_resume_content_same_page(page);
    pdf_advance(&page_height);
    pdf_advance(&page_height);
}



void    pdf_print_distance_table (world_fmt * world, option_fmt * options, data_fmt * data)
{
  (void) world;
    const double offset = 60;
    long i;
    long j;
    double right_margin = (double) HPDF_Page_GetWidth(page) - 2.0*55.0 - offset;
    left_margin = 55;
    double lx=left_margin + 80;

    if(!options->geo)
        return;

    pdf_advance(&page_height);
    /* PDF/UA: suspend pdf_print_options()' Sect span for this Table */
    pretty_ua_suspend_content_same_page(page);
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pretty_ua_push(HPDF_UA_ROLE_CAPTION);
    pretty_ua_begin_content(page);
    { char capt_[LINESIZE]; mysnprintf(capt_, LINESIZE, "Distance among populations:"); pdf_print_contents_at(left_margin, page_height, capt_); }
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* CAPTION */
    pdf_advance(&page_height); /* after the caption/header cell is closed */
    pdf_advance(&page_height);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
    pretty_ua_begin_content(page);
    pdf_printf (left_margin, page_height, 'L', "Population");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: corner cell */
    for (i = 0; i < data->numpop; i++)
    {
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        pretty_ua_begin_content(page);
        pdf_printf (lx, page_height, 'L', "%3li", options->newpops[i]);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: column header */
        lx += offset;
        if(lx > right_margin)
        {
            lx = left_margin + 80;
            pdf_advance(&page_height);
        }
    }
    pretty_ua_pop(); /* TR: header row */
    for (i = 0; i < data->numpop; i++)
    {
        lx = left_margin + 80;
        pdf_advance(&page_height);
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
        pretty_ua_begin_content(page);
        pdf_printf (left_margin, page_height, 'L', "%3li %-15.15s",options->newpops[i],  data->popnames[i]);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: row header */
        for (j = 0; j < data->numpop; j++)
        {
            pretty_ua_push(HPDF_UA_ROLE_TD);
            pretty_ua_begin_content(page);
            pdf_printf(lx, page_height, 'L', " %10.4f ", data->ogeo[j][i]);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TD */
            lx += offset;
            if(lx > right_margin)
            {
                lx = left_margin + 80;
                pdf_advance(&page_height);
            }
        }
        pretty_ua_pop(); /* TR: data row */
    }
    pretty_ua_pop(); /* TABLE */
    pretty_ua_resume_content_same_page(page);
    pdf_advance(&page_height);
    pdf_advance(&page_height);
}



void pdf_print_options(world_fmt * world, option_fmt *options, data_fmt * data)
{
  //const char text[8][20]={"All", "Multiplier", "Exponent.", "Exp window", "Gamma", "Uniform", "Truncated Normal", "-"};
  long slen;
  char s[LINESIZE];
  char ptypename[STRSIZE];
  double page_width;
  //page_height = *orig_page_height;
  left_margin = 55;
  double right_margin = 300.;
  double w;
  //double width[11]={0, 85, 100, 105, 150, 210, 260, 300, 360, 420, 480};
  double width[11]={0, -20, 100, 110, 180, 230, 290, 340, 400, 440, 500};
  double width2[2]={0, 240};
  char *title = "Options";
  long i, j, tt, ii;
  //long pop;
  char mytext[LINESIZE];
  char mytext1[LINESIZE];
  char mytext2[LINESIZE];
  char mytext3[LINESIZE];
  char mytext4[LINESIZE];
  char mytext5[LINESIZE];
  char mytext6[LINESIZE];
  char seedgen[LINESIZE], spacer[LINESIZE];
  //char fromstring[LINESIZE];
  //char tostring[LINESIZE];
  //char **paramtgen;
  boolean inheritance_table = FALSE;
  char * priorkind = (char *) mycalloc(LINESIZE, sizeof(char));
  //xcode page_width = HPDF_Page_GetWidth(page) - 120;
  //charvec2d(&paramtgen,PRIOR_SIZE,LINESIZE);
  char *paramtgen, *parammgen;
  paramtgen = (char *) mycalloc(2*LINESIZE,sizeof(char));
  parammgen = paramtgen + LINESIZE;
  HPDF_UA_StructElem options_title_elem;
  HPDF_UA_StructElem options_sect_elem;
  HPDF_UA_StructElem table_elem;
  HPDF_UA_StructElem tr_elem;
  HPDF_UA_StructElem cell_elem;

        switch ((short) options->autoseed)
        {
            case AUTO:
                strcpy (seedgen, "with internal timer");
                strcpy (spacer, "  ");
                break;
            case NOAUTOSELF:
                strcpy (seedgen, "from parmfile");
                strcpy (spacer, "      ");
                break;
            case NOAUTO:
                strcpy (seedgen, "from seedfile");
                strcpy (spacer, "      ");
                break;
            default:
                strcpy (seedgen, "ERROR");
                strcpy (spacer, " ");
                break;
        }
	fill_printvar_startparam(options, &paramtgen, &parammgen);
    HPDF_Page_SetFontAndSize (page, helvob, 18.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    page_width = (double) HPDF_Page_GetWidth(page);
    right_margin = page_width - 55.0;
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    HPDF_Page_SetRGBFill(page, 0.f, 0.f, 0.f);
    HPDF_Page_SetLineWidth(page, 1);
    /* title drawn inline (not via pdf_print_section_title()), so it gets
       its own H2 here, matching that helper's convention */
    options_title_elem = pretty_ua_push(HPDF_UA_ROLE_H2);
    (void) options_title_elem;
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2 */
    page_height -= 20;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    page_height -= 20;
    HPDF_Page_SetFontAndSize (page, helv, 10.);
    /* the label/value settings below are one Sect, closed at the very end;
       pdf_new_page() closes and reopens the open span across page breaks */
    options_sect_elem = pretty_ua_push(HPDF_UA_ROLE_SECT);
    (void) options_sect_elem;
    pretty_ua_begin_content(page);
    switch (options->datatype)
    {
        case 'a':
            pdf_print_contents_at(left_margin, page_height,"Datatype:");
            pdf_printf_right_next(left_margin, &page_height,"Allelic data");
            pdf_print_contents_at(left_margin, page_height,"Missing data:");
            pdf_printf_right_next(left_margin, &page_height,"%s\n",options->include_unknown ? "included" : "not included");
            break;
        case 'b':
            pdf_print_contents_at(left_margin, page_height,"Datatype:");
            pdf_printf_right_next(left_margin, &page_height,"Microsatellite data [Brownian motion]\n");
            pdf_print_contents_at(left_margin, page_height,"Missing data:");
            pdf_printf_right_next(left_margin, &page_height,"%s\n",options->include_unknown ? "included" : "not included");
            break;
        case 'm':
            pdf_print_contents_at(left_margin, page_height,"Datatype:");
            if(options->msat_option == SINGLESTEP)
                pdf_printf_right_next(left_margin, &page_height,"Microsatellite data [Singlestep model]\n");
            else
                pdf_printf_right_next(left_margin, &page_height,"Microsatellite data [Multistep model (Tune=%f, P_increase=%f)]\n",
                                      options->msat_tuning[0], options->msat_tuning[1]);
            pdf_print_contents_at(left_margin, page_height,"Missing data:");
            pdf_printf_right_next(left_margin, &page_height,"%s\n",options->include_unknown ? "included" : "not included");
            break;
        case 's':
            pdf_print_contents_at(left_margin, page_height,"Datatype:");
            pdf_printf_right_next(left_margin, &page_height,"DNA sequence data\n");
            break;
        case 'n':
            pdf_print_contents_at(left_margin, page_height,"Datatype:");
            pdf_printf_right_next(left_margin, &page_height,"Single nucleotide polymorphism data\n");
            break;
        case 'h':
            pdf_print_contents_at(left_margin, page_height,"Datatype:");
            pdf_printf_right_next(left_margin, &page_height,"Single nucleotide polymorphism data(Hapmap formatting)\n");
            break;
        case 'u':
            pdf_print_contents_at(left_margin, page_height,"Datatype:");
            pdf_printf_right_next(left_margin, &page_height,"Single nucleotide polymorphism data (PANEL)\n");
            break;
        case 'f':
            pdf_print_contents_at(left_margin, page_height,"Datatype:");
            pdf_printf_right_next(left_margin, &page_height,"Ancestral state method\n");
            break;
    }
    
    pdf_advance(&page_height);
    pdf_print_contents_at(left_margin, page_height,"Inheritance multipliers in use for Thetas:");
    pdf_advance(&page_height);
    //left_margin += HPDF_Page_TextWidth(page, "Inheritance scalers in use for Thetas: ");
    for(i=0;i<data->loci;i++)
    {
        if(options->inheritance_scalars[i]<1.0 || options->inheritance_scalars[i]>1.0)
        {
            inheritance_table = TRUE;
            break;
        }
    }
    if (inheritance_table)
    {
        for(i=0;i<data->loci;i++)
        {
            if(i<options->inheritance_scalars_numalloc)
	      pdf_printf_cell(&left_margin, &page_height, page_width-55.0, "%2.2f", (double) options->inheritance_scalars[i]);
            else
	      pdf_printf_cell(&left_margin, &page_height, page_width-55.0, "%2.2f", (double) options->inheritance_scalars[options->inheritance_scalars_numalloc-1]);
        }
    }
    else
    {
        pdf_print_contents_at(left_margin, page_height,"All loci use an inheritance multiplier of 1.0");
    }
    pdf_advance(&page_height);
    //left_margin = *orig_left_margin;
    //pdf_print_contents_at(left_margin, page_height,"[The locus with a scaler of 1.0 used as reference]");
    //pdf_advance(&page_height);
    
    
    if(options->randomsubset > 0)
    {
        pdf_advance(&page_height);
        pdf_print_contents_at(left_margin, page_height,"Data set was subsampled: used a random sample of size:");
        pdf_advance(&page_height);
        if (options->randomsubsetseed > 0)
            pdf_printf_right_next(left_margin, &page_height,"%5li and seed %8li", options->randomsubset,options->randomsubsetseed);
        else
            pdf_printf_right_next(left_margin, &page_height,"%5li", options->randomsubset);
        pdf_advance(&page_height);
    }
    
        pdf_print_contents_at(left_margin, page_height,"Random number seed:");
        pdf_printf_right_next(left_margin, &page_height,"(%s)%s%20li", seedgen, " ",
                              options->saveseed);
        pdf_printf_next(left_margin, &page_height,"Start values:");
        pdf_print_contents_at(left_margin + 10, page_height,"Theta values were generated");
        pdf_printf_right_next(left_margin, &page_height," %s", paramtgen);
        if (options->startguess[THETAPRIOR][0] == OWN)
        {
            //xcode ii = 0;
            left_margin += 10;
            pdf_print_contents_at(left_margin, page_height,"Theta = ");
            left_margin += (double) HPDF_Page_TextWidth(page, "Theta = ");
            for (i = 0; i < options->startparam.numtheta; i++)
            {
	      pdf_printf_cell(&left_margin, &page_height, page_width-55.0, "%.5f", (double) options->startparam.theta[i]);
            }
            //left_margin = *orig_left_margin;
            pdf_advance(&page_height);
        }
        
        if(options->usem)
            pdf_print_contents_at(left_margin + 10, page_height,"M values were generated");
        else
            pdf_print_contents_at(left_margin + 10, page_height,"xNm values were generated");
        
        pdf_printf_right_next(left_margin, &page_height," %s", parammgen);
        
        //left_margin = *orig_left_margin + 10;
        if (options->startguess[MIGPRIOR][0] == OWN)
        {
            tt = 0;
            if (options->usem)
                pdf_print_contents_at(left_margin, page_height,"M-matrix:");
            else
                pdf_print_contents_at(left_margin, page_height,"xNm-matrix:");
            pdf_advance(&page_height);
            if (options->startparam.nummig == 1)
            {
                pdf_printf_cell(&left_margin, &page_height, page_width-55.0,
                                "%5.2f [all are the same]", (double) options->startparam.mig[tt]);//xcode replaced tt++ with tt
            }
            else
            {
                for (i = 0; i < world->numpop; i++)
                {
                    //xcode  ii = 0;
                    for (j = 0; j < world->numpop; j++)
                    {
                        if (i != j)
                        {
                            pdf_printf_cell(&left_margin, &page_height, page_width-55.0,
                                            " %5.*f, ",options->usem ? 1 : 5, (double) options->startparam.mig[tt++]);
                        }
                        else
                        {
                            pdf_printf_cell(&left_margin,
                                            &page_height, page_width-55.0, "   -   ");
                        }
                    }
                    //left_margin = *orig_left_margin;
                    pdf_advance(&page_height);
                }
                //left_margin = *orig_left_margin;
                pdf_advance(&page_height);
            }
        }
    pdf_print_connection_table (world, options, data);
    pdf_print_distance_table (world, options, data);
    pdf_print_param_order(world);
    //left_margin = *orig_left_margin;
    if (options->gamma)
    {
        pdf_print_contents_at(left_margin, page_height,"Mutation rate among loci:");
        pdf_printf_right_next(left_margin, &page_height,"from a Gamma distribution\n");
        pdf_printf_right_next(left_margin, &page_height,"Initial scale parameter alpha = %f\n",
                              options->alphavalue);
        if (options->custm[world->numpop2] == 'c')
        {
            pdf_printf_next(left_margin + 300, &page_height,"and is constant [will not be estimated]\n");
        }
    }
    else
    {
        if(options->bayesmurates)
        {
            pdf_printf_right_next(left_margin, &page_height,"Mutation rate is estimated %s", world->loci > 1 ?
                                  "for all loci" : "");
        }
        else
        {
            pdf_print_contents_at(left_margin, page_height,"Mutation rate among loci:");
            if (options->murates && world->loci > 1)
            {
                if(options->murates_fromdata)
                    pdf_printf_right_next(left_margin, &page_height,"Varying ([crudely] estimated from data)");
                else
                    pdf_printf_right_next(left_margin, &page_height,"Varying (user input)");
                pdf_print_contents_at(left_margin + 10, page_height,"Rates per locus: ");
                ii=0;
                for (i = 0; i < world->loci-1; i++)
                {
                    mysnprintf(mytext,LINESIZE,"%.5f, ", options->mu_rates[i]);
                    if (i % 6 == 5)
                    {
                        ii=0;
                        pdf_advance(&page_height);
                        pdf_print_contents_at(left_margin + 100 + ii * 60, page_height,mytext);
                    }
                    else
                    {
                        pdf_print_contents_at(left_margin + 100 + ii * 60, page_height,mytext);
                    }
                    ii++;
                }
                if(i % 6 == 5)
                {
                    ii=0;
                    pdf_advance(&page_height);
                }
                pdf_printf_next(left_margin + 100 + ii * 60, &page_height,"%.5f", options->mu_rates[i]);
            }
            else
                pdf_printf_right_next(left_margin, &page_height,"Mutation rate is constant %s", world->loci > 1 ?
                                      "for all loci" : "");
        }
    }
#ifdef UEP
    if (options->uep)
    {
        pdf_printf_next(left_margin, &page_height,"0/1 polymorphism analysis, with 0/1 data in file:");
        pdf_printf_right_next(left_margin, &page_height,"%s\n", options->uepfilename);
        pdf_printf_right_next(left_margin, &page_height,"with forward mutation rate %f*mu\n",
                              options->uepmu);
        pdf_printf_right_next(left_margin, &page_height,"with back mutation rate %f*mu\n",
                              options->uepnu);
        pdf_printf_right_next(left_margin, &page_height,"with base frequencies \"0\"=%f and \"1\"=%f\n",
                              options->uepfreq0,options->uepfreq1);
    }
#endif
    pdf_advance(&page_height);
    
    pdf_print_contents_at(left_margin, page_height,"Analysis strategy:");
    pdf_printf_right_next(left_margin, &page_height,"Bayesian inference");
    //pdf_advance(&page_height);
    pdf_print_contents_at(left_margin, page_height," -Population size estimation:");
    switch(options->tri_mlalpha)
      {
      case ESTIMATE:
	mysnprintf(mytext6,LINESIZE,"Mittag-Leffler with alpha (estimated)");
	break;
      case FIXED:
	slen = mysnprintf(s,LINESIZE,"{%.2f",options->mlalpha[0]);
	{
	  int i;
	  for (i=1; i < options->mlalpha_numalloc; i++)
	    slen += mysnprintf(s+slen,STRSIZE,", %.2f", options->mlalpha[i]);
	}
	slen += snprintf(s+slen, STRSIZE, "}");
	mysnprintf(mytext6,LINESIZE,"Mittag-Leffler with alpha=%s",s);
	break;
      default:
	mysnprintf(mytext6,LINESIZE,"Exponential waiting times");
      }
    if (options->tri_mlalpha != NO)
      {   /* the clock's time scale, mittag-leffler-scale */
	size_t l = strlen(mytext6);
	mysnprintf(mytext6 + l, LINESIZE - l, ", time scale %s",
		   options->mlscale == ML_SCALE_LOCUS ? "locus"
		   : (options->mlscale == ML_SCALE_SITE ? "site" : "invariant"));
      }
    pdf_printf_right_next(left_margin, &page_height,"%s",mytext6);
    //pdf_advance(&page_height);

    if(world->has_growth)
      {
	pdf_print_contents_at(left_margin, page_height," -Population growth estimation: Growth [Exponential]\n");
	pdf_advance(&page_height);
      }
        if (world->numpop>1)
      {
	if(world->has_migration)
	  {
	    pdf_print_contents_at(left_margin, page_height," -Geneflow estimation:");
	    pdf_printf_right_next(left_margin, &page_height,"%s", mytext6);
	    //pdf_advance(&page_height);
	  }
	if(world->has_speciation)
	  {
	    switch(world->species_model_dist)
	      {
	      case WEIBULL_DIST:
		pdf_print_contents_at(left_margin, page_height," -Divergence time estimation:");
		pdf_printf_right_next(left_margin, &page_height,"Weibull Distribution (mean and spread parameter)");
		//pdf_advance(&page_height);
		break;
	      case EXP_DIST:
		pdf_print_contents_at(left_margin, page_height," -Divergence time estimation:");
		pdf_printf_right_next(left_margin, &page_height,"Exponential Distribution (mean)");
		break;
	      case NORMAL_DIST:
	      case NORMALSHORTCUT_DIST:
	      default:
		pdf_print_contents_at(left_margin, page_height," -Divergence time estimation:");
		pdf_printf_right_next(left_margin, &page_height,"Normal Distribution (mean and standard dev.)");
		//pdf_advance(&page_height);
		break;
	      }
	  }
      }	
    pdf_advance(&page_height);
    pdf_print_contents_at(left_margin, page_height,"Proposal distributions for parameter");
    pdf_advance(&page_height);
    /* each row is one pdf_print_tableline() call, so one TH/TD per row;
       the ambient Sect content span is suspended for the table */
    pretty_ua_suspend_content_same_page(page);
    table_elem = pretty_ua_push(HPDF_UA_ROLE_TABLE);
    (void) table_elem;
    tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
    (void) tr_elem;
    cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
    (void) cell_elem;
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_tableline(width2, "%s %s", "Parameter", "Proposal");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: header row */
    pretty_ua_pop(); /* TR: header row */
    pdf_advance(&page_height);
    tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
    cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_print_tableline(width2, "%s %s", "Theta",
			is_proposaltype2(options->slice_sampling[THETAPRIOR], options->multiplier_proposal[THETAPRIOR]));
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD */
    pretty_ua_pop(); /* TR */
    pdf_advance(&page_height);
    if (world->has_migration)
      {
	pdf_advance(&page_height);
	tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_print_tableline(width2, "%s %s", options->usem ? "M" : "xNm",
			    is_proposaltype2(options->slice_sampling[MIGPRIOR], options->multiplier_proposal[MIGPRIOR]));
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD */
	pretty_ua_pop(); /* TR */
      }
    if (world->has_speciation)
      {
	pdf_advance(&page_height);
	tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_print_tableline(width2, "%s %s", "Divergence",
			    is_proposaltype2(options->slice_sampling[SPLITPRIOR], options->multiplier_proposal[SPLITPRIOR]));
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD */
	pretty_ua_pop(); /* TR */
	pdf_advance(&page_height);
	tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_print_tableline(width2, "%s %s", "Divergence Spread",
			    is_proposaltype2(options->slice_sampling[SPLITSTDPRIOR], options->multiplier_proposal[SPLITSTDPRIOR]));
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD */
	pretty_ua_pop(); /* TR */
      }
    if (world->has_growth)
      {
	pdf_advance(&page_height);
	tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_print_tableline(width2, "%s %s", "Growth",
			    is_proposaltype2(options->slice_sampling[GROWTHPRIOR], options->multiplier_proposal[GROWTHPRIOR]));
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD */
	pretty_ua_pop(); /* TR */
      }
    if(options->bayesmurates)
      {
	pdf_advance(&page_height);
	tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_print_tableline(width2, "%s %s", "Rate",
			    is_proposaltype2(options->slice_sampling[RATEPRIOR], options->multiplier_proposal[RATEPRIOR]));
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD */
	pretty_ua_pop(); /* TR */
      }
    pdf_advance(&page_height);
    tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
    cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_print_tableline(width2, "%s %s", "Genealogy",
			"Metropolis-Hastings");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD */
    pretty_ua_pop(); /* TR */
    pdf_advance(&page_height);
    pretty_ua_pop(); /* TABLE: Proposal distributions for parameter */
    pretty_ua_resume_content_same_page(page);
    pdf_advance(&page_height);
    // effective per-move update frequencies: choices[] is cumulative, so each
    // move's probability is the difference to the previous entry. A move given
    // a weight in the parmfile but shown as 0.00000 here is switched off.
    {
      double *cch = world->options->choices;
      double pch[NUMBER_OF_UPDATES];
      long ci;
      char mytextf[LINESIZE];
      // BUG FIX: this array had only 8 entries for NUMBER_OF_UPDATES==9 (it
      // predates the Window move), so the loop below read chnames[8] out of
      // its initializer -- implicitly NULL, passed straight to a %s in
      // pdf_print_tableline(). Found while porting this function to
      // migrate-codex-7.
      const char *chnames[NUMBER_OF_UPDATES] = {
	"Genealogy (tree rearrangement)", "Parameters (Theta, M, ...)",
	"Haplotypes", "Time parameters (skyline)", "Assignment of individuals",
	"Sequencing error", "Mittag-Leffler alpha", "Scaler (Theta*c, M/c, times*c)",
	"Window (local-M + windowed history)"};
      pch[0] = cch[0];
      for (ci = 1; ci < NUMBER_OF_UPDATES; ci++)
	pch[ci] = cch[ci] - cch[ci-1];
      pdf_print_contents_at(left_margin, page_height,"Update frequencies (effective probability per step)");
      pdf_advance(&page_height);
      /* no drawn header row: each row's move name is its row header (TH) */
      pretty_ua_suspend_content_same_page(page);
      table_elem = pretty_ua_push(HPDF_UA_ROLE_TABLE);
      for (ci = 0; ci < NUMBER_OF_UPDATES; ci++)
	{
	  tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	  cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
	  pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
	  pretty_ua_begin_content(page);
	  pdf_print_tableline(width2, "%s", chnames[ci]);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TH */
	  cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  mysnprintf(mytextf, LINESIZE, "%.5f", pch[ci]);
	  pdf_print_tableline(width2 + 1, "%s", mytextf);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD */
	  pretty_ua_pop(); /* TR */
	  pdf_advance(&page_height);
	}
      if (pch[SCALERUPDATE] > 0.0)
	{
	  tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	  cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
	  pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
	  pretty_ua_begin_content(page);
	  pdf_print_tableline(width2, "%s", "  scaler multiplier bound b = 1 + delta");
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TH */
	  cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  mysnprintf(mytextf, LINESIZE, "%.5f", 1.0 + world->options->scaler_delta);
	  pdf_print_tableline(width2 + 1, "%s", mytextf);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD */
	  pretty_ua_pop(); /* TR */
	  pdf_advance(&page_height);
	}
      if (pch[WINDOWUPDATE] > 0.0)
	{
	  // parity with the ASCII version in options.c (print_update_frequencies),
	  // which already shows this detail; the PDF table was missing it.
	  tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	  cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
	  pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
	  pretty_ua_begin_content(page);
	  pdf_print_tableline(width2, "%s", "  window log-M step (start) / branches");
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TH */
	  cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  mysnprintf(mytextf, LINESIZE, "%.5f / %li", world->options->window_delta, world->options->window_size);
	  pdf_print_tableline(width2 + 1, "%s", mytextf);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD */
	  pretty_ua_pop(); /* TR */
	  pdf_advance(&page_height);
	}
      pretty_ua_pop(); /* TABLE: Update frequencies */
      pretty_ua_resume_content_same_page(page);
      pdf_advance(&page_height);
    }
    pdf_print_contents_at(left_margin, page_height,"Prior distribution for parameter");
    pdf_advance(&page_height);
    pretty_ua_suspend_content_same_page(page);
    table_elem = pretty_ua_push(HPDF_UA_ROLE_TABLE);
    tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
    cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_tableline(width, "%s %s %s %s %s %s %s %s %s %s %s", "Parameter", " ", " ", " ", "Prior", "Minimum",  "Mean*",  "Maximum", "Delta", "Bins","UpdateFreq");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: header row */
    pretty_ua_pop(); /* TR: header row */
    pdf_advance(&page_height);

    prior_fmt *p = options->bayes_priors;
    long pnum = options->bayes_priors_num;
    long z=1;
    long numparam=0;
    //for(i=0; i < options->bayes_priors_num; i++)
    for(i=0; i < pnum; i++)
      {
	long pa=i;
    	if(shortcut(i,world,&pa))
	  continue;
	else
	  numparam++;
      }
    mysnprintf(mytext5,LINESIZE,"%5.5f", (world->options->choices[1] - world->options->choices[0])/numparam);
    for(i=0; i < pnum; i++)
      {
	long pa=i;
	prior_fmt *ptr = &p[i];
	switch(ptr->type)
	  {
	  case THETAPRIOR: 	  mysnprintf(ptypename,STRSIZE,"%-s","Theta");break;
	  case GROWTHPRIOR: 	  mysnprintf(ptypename,STRSIZE,"%-s","Growth");break;
	  case MIGPRIOR: 	  mysnprintf(ptypename,STRSIZE,"%-s",options->usem ? "M" : "xNm");break;
	  case RATEPRIOR: 	  mysnprintf(ptypename,STRSIZE,"%-s","Rate modif.");break;
	  case SPECIESTIMEPRIOR: 	  mysnprintf(ptypename,STRSIZE,"%-s","Splittime mean");break;
	  case MLFPRIOR: 	  mysnprintf(ptypename,STRSIZE,"%-s","ML-alpha");break;
	  }
	if(shortcut(i,world,&pa))
	  continue;
	char fstr[4];
	char tstr[4];
	long from = p[pa].from;
	long to = p[pa].to;
	if (from== -1)
	  mysnprintf(fstr,4,"*  ");
	else
	  mysnprintf(fstr,4,"%2li",from+1);
	if (to == - 1)
	  mysnprintf(tstr,4,"*");
	else
	  mysnprintf(tstr,4,"%li",to+1);
	is_priorkind(ptr, priorkind);
	tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
	cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
	pretty_ua_begin_content(page);
	pdf_print_tableline(width, "%3li %s %s %s %s %s %s %s %9.9s %6.6s %s", z++ /*pa*/, ptypename, fstr, tstr,
			    //text[is_priortype(options->bayes_priors,options->bayes_priors_num, options->bayes_priors[pa].type)],
                           priorkind,
                           pdf_prior_number(mytext1, ptr->min),
                           pdf_prior_number(mytext2, ptr->mean),
                           pdf_prior_number(mytext3, ptr->max),
                           show_priordelta(mytext4, ptr),
                           show_priorbins(mytext, ptr),
			    mytext5
			    );
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TD */
	pretty_ua_pop(); /* TR: data row */
	pdf_advance(&page_height);
      }
    pretty_ua_pop(); /* TABLE: Prior distribution for parameter */
    pretty_ua_resume_content_same_page(page);
    pdf_print_contents_at(left_margin, page_height,"[* * means priors were set globally]");   
    pdf_advance(&page_height);
    pdf_advance(&page_height);

    char smoothing1[STRSIZE] = {"--"};
    char smoothing2[STRSIZE] = {"--"};
    switch(options->smoothing[0])
      {
      case BINNING: mysnprintf(smoothing1,STRSIZE,"BINNING"); break;
      case KERNEL: mysnprintf(smoothing1,STRSIZE,"KERNEL SMOOTHING (window=%li)",options->smoothing_window[0]*2+1); break;
      }
    switch(options->smoothing[1])
      {
      case NONE: mysnprintf(smoothing2,STRSIZE,"NO SMOOTHING"); break;
      case AVERAGE: mysnprintf(smoothing2,STRSIZE,"MOVING AVERAGE SMOOTHING (window=%li)",options->smoothing_window[1]*2+1); break;
      case SAVITZKY: mysnprintf(smoothing2,STRSIZE,"SAVITZKY-GOLAY SMOOTHING (window=%li)",options->smoothing_window[1]*2+1); break;
      }
    /* TODO smothing section needs better explanation and also needs to be called
       currently this is using bayes_smooth and not kernel_smooth or savitzky()*/

    pdf_print_contents_at(left_margin, page_height,"Posterior distribution:");
    pdf_advance(&page_height);
    pdf_print_contents_at(left_margin, page_height,"Parameter values were collected using MCMC, these values");
    pdf_advance(&page_height);
    mysnprintf(mytext,LINESIZE,"were then used to generate the posterior histograms using %s",smoothing1);
    pdf_print_contents_at(left_margin, page_height,mytext);
    pdf_advance(&page_height);
    mysnprintf(mytext,LINESIZE,"and subsequent %s for combination over loci\n", smoothing2);
    pdf_print_contents_at(left_margin, page_height, mytext);
    pdf_advance(&page_height);
    pdf_advance(&page_height);
    //*/
    
        pdf_print_contents_at(left_margin, page_height,"Markov chain settings:");
        pdf_printf_right_next(left_margin, &page_height, "Long chain");
        /* chain settings as a table: label = TH (scope Row), value = TD.
           pdf_printf_right_next() advances while the TD is still open;
           pdf_new_page() carries the open span over a page break. */
        pretty_ua_suspend_content_same_page(page);
        table_elem = pretty_ua_push(HPDF_UA_ROLE_TABLE);

        tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
        pretty_ua_begin_content(page);
        pdf_print_contents_at(left_margin, page_height,"Number of chains");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH */
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin+10), page_height,"%20li", options->lchains);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD */
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height); /* after the row is closed */

        tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
        pretty_ua_begin_content(page);
        pdf_print_contents_at(left_margin + 10, page_height,"Recorded steps [a]");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH */
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin + 10), page_height,"%20li", options->lsteps);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD */
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height); /* after the row is closed */

        tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
        pretty_ua_begin_content(page);
        pdf_print_contents_at(left_margin + 10, page_height,"Increment (record every x step [b]");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH */
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
        pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin+10), page_height,"%20li", options->lincrement);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD */
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height); /* after the row is closed */

        tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
        pretty_ua_begin_content(page);
	pdf_print_contents_at(left_margin + 10, page_height,"Number of concurrent chains (replicates) [c]");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH */
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
	pdf_printf_ralign(left_margin + 340, page_height," ");
	pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin + 10), page_height,"%20li", options->replicate ?
			      options->replicatenum : 1);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD */
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height); /* after the row is closed */

        tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
        pretty_ua_begin_content(page);
	pdf_print_contents_at(left_margin + 10, page_height,"Visited (sampled) parameter values [a*b*c]");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH */
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
        pretty_ua_begin_content(page);
	// pdf_printf_ralign(left_margin + 340, page_height,"%20li",
	//                  options->ssteps * options->sincrement*(options->replicate ? options->replicatenum : 1));
	pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin + 10), page_height,"%20li", options->lsteps * options->lincrement*(options->replicate ? options->replicatenum : 1));
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TD */
        pretty_ua_pop(); /* TR */
        pdf_advance(&page_height); /* after the row is closed */
        if (options->burn_in > 0)
        {
            tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
            cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
            pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
            pretty_ua_begin_content(page);
            pdf_print_contents_at(left_margin + 10, page_height,"Number of discard trees per replicate (burn-in * b)");
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TH */
            cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
            pretty_ua_begin_content(page);
	    pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin + 10), page_height,"%c%li", options->burnin_autostop, (long) options->burn_in * options->lincrement);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TD */
            pretty_ua_pop(); /* TR */
            pdf_advance(&page_height); /* after the row is closed */
        }
        if (options->movingsteps)
        {
            tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
            cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
            pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
            pretty_ua_begin_content(page);
            pdf_print_contents_at(left_margin + 10, page_height,"Forcing percentage of new genealogies");
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TH */
            cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
            pretty_ua_begin_content(page);
            //    pdf_printf(left_margin + 360, page_height,"%5.2f",   (MYREAL) options->acceptfreq);
            pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin + 10), page_height,"%5.2f",   (MYREAL) options->acceptfreq);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TD */
            pretty_ua_pop(); /* TR */
            pdf_advance(&page_height); /* after the row is closed */
        }
        if (options->lcepsilon < LONGCHAINEPSILON)
        {
            tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
            cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
            pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
            pretty_ua_begin_content(page);
            pdf_print_contents_at(left_margin + 10, page_height,"Forcing parameter-likelihood improvement");
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TH */
            cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
            pretty_ua_begin_content(page);
            //    pdf_printf(left_margin + 360, page_height,"%20.5f",   (MYREAL) options->lcepsilon);
            pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin + 10), page_height,"%20.5f",   (MYREAL) options->lcepsilon);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TD */
            pretty_ua_pop(); /* TR */
            pdf_advance(&page_height); /* after the row is closed */
        }
        pretty_ua_pop(); /* TABLE: Markov chain settings */
        pretty_ua_resume_content_same_page(page);

        pdf_advance(&page_height);
        
	if(options->heating > 0)
	  pdf_printf_next(left_margin, &page_height,"Multiple Markov chains:");
               
        if (options->heating > 0)
        {
            pdf_printf(left_margin+10, page_height,'L', "%s heating scheme", options->adaptiveheat!=NOTADAPTIVE ? ( options->adaptiveheat==STANDARD ? "Adaptive_standard" : "Bounded_adaptive") : "Static");
            pdf_printf_right_next(left_margin, &page_height, "%li chains with %s temperatures",
                                  options->heated_chains, options->adaptiveheat!=NOTADAPTIVE ? "start values" : "" );
            for (i = options->heated_chains - 1; i >= 0; i--)
                pdf_printf_right(right_margin - i * 50, page_height,"%5.2f ", options->heat[i]);
            pdf_advance(&page_height);
            
            pdf_printf_right_next(left_margin, &page_height,"Swapping interval is %li\n",
                                  options->heating_interval);
        }
    
    pdf_advance(&page_height);
    pdf_printf_next(left_margin, &page_height,"Print options:\n");
        pdf_print_contents_at(left_margin + 10, page_height,"Data file:");
        pdf_printf_right_next(left_margin, &page_height,"%s", options->infilename);
        pdf_print_contents_at(left_margin + 10, page_height,"Parameter file:");
	pdf_printf_right_next(left_margin, &page_height,"%s", options->parmfilename);
        pdf_print_contents_at(left_margin + 10, page_height,"Haplotyping is turned on:");
        pdf_printf_right_next(left_margin, &page_height,"%s", options->haplotyping ?
                              (options->haplotyping_report ?
                               "YES: report of haplotype probabilities"
                               : "YES: NO report of haplotype probabilities")
                              : "NO");
        pdf_print_contents_at(left_margin + 10, page_height,"Output file:");
        pdf_printf_right_next(left_margin, &page_height,"%s", options->outfilename);
        if(options->writelog)
        {
            pdf_print_contents_at(left_margin + 10, page_height,"Log file:");
            pdf_printf_right_next(left_margin, &page_height,"%s", options->logfilename);
        }
        
	/* only when written (bayes-file= / bayes-allfile=), as in the text outfile */
	if (options->has_bayesfile)
	  {
	    pdf_print_contents_at(left_margin + 10, page_height,"Posterior distribution raw histogram file:");
	    pdf_printf_right_next(left_margin, &page_height,"%s\n", options->bayesfilename);
	  }
	if (options->has_bayesmdimfile)
	  {
	    pdf_print_contents_at(left_margin + 10, page_height,"Raw data from the MCMC run:");
	    pdf_printf_right_next(left_margin, &page_height,"%s\n", options->bayesmdimfilename);
	  }
        
        pdf_print_contents_at(left_margin + 10, page_height,"Print data:");
        pdf_printf_right_next(left_margin, &page_height,"%45.45s", options->printdata ? "Yes" : "No");
        
        pdf_printf(left_margin + 10, page_height,'L', "Print genealogies [only some for some data type]:");
        switch (options->treeprint)
        {
            case myNONE:
                pdf_printf_right_next(left_margin, &page_height,"None");
                break;
            case ALL:
                pdf_printf_right_next(left_margin, &page_height,"Yes, all");
                break;
            case LASTCHAIN:
                pdf_printf_right_next(left_margin, &page_height,"Yes, only those in last chain");
                break;
            case BEST:
                pdf_printf_right_next(left_margin, &page_height,"Yes, only the best");
                break;
        }
        if (options->mighist)
        {
            pdf_print_contents_at(left_margin + 10, page_height,"Histogram of the frequency of migration events");
            pdf_printf_right_next(left_margin, &page_height,"%s", options->mighistfilename);
        }

    pretty_ua_end_content(page);
    pretty_ua_pop(); /* SECT */

    //*orig_page_height = page_height;
    //*orig_left_margin = left_margin;
    myfree(priorkind);
    //free_charvec2d(paramtgen);
    myfree(paramtgen);
}


void pdf_print_ratetbl (world_fmt * world, option_fmt * options, long locus, char header)
{
  (void) options;
  boolean doprint=TRUE;
  //double page_height = *orig_page_height;
  long i;
  double page_width =  (double) HPDF_Page_GetWidth(page);
  mutationmodel_fmt *s, *sp;
    long sublocus;
    const long sublocistart = world->sublocistarts[locus];
    const long sublociend   = world->sublocistarts[locus+1];
    /* PDF/UA: one TR with one cell per printed line; the TABLE is pushed
       and popped by the caller, pdf_print_data_summary() */
    if(header=='A' || header == 'C')
      {
	pretty_ua_push(HPDF_UA_ROLE_CAPTION);
	pretty_ua_begin_content(page);
	pdf_print_contents_at(left_margin, page_height,"Site rate variation and probabilities:");
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* CAPTION */
        pdf_advance(&page_height);
	pretty_ua_push(HPDF_UA_ROLE_TR);
	pretty_ua_push(HPDF_UA_ROLE_TH);
	pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
	pretty_ua_begin_content(page);
	pdf_printf(left_margin, page_height,'L', "Locus Sublocus Region type     Rate of change    Probability  Patch size");
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TH */
	pretty_ua_pop(); /* TR: header row */
        pdf_advance(&page_height);
	pretty_ua_begin_artifact(page);
	pdf_draw_line(50, page_height, page_width-50, page_height);
	pretty_ua_end_artifact(page);
	if(header=='C')
	  {
	    pdf_advance(&page_height);
	    pretty_ua_push(HPDF_UA_ROLE_TR);
	    pretty_ua_push(HPDF_UA_ROLE_TD);
	    pretty_ua_begin_content(page);
	    pdf_printf(left_margin, page_height,'L', "[compressed - only loci that are different than the one before are shown]");
	    pretty_ua_end_content(page);
	    pretty_ua_pop(); /* TD */
	    pretty_ua_pop(); /* TR */
	  }
      }
    for(sublocus=sublocistart; sublocus < sublociend; sublocus++)
      {
	s = &world->mutationmodels[sublocus];
	if(header=='G')
	  {
	    doprint=FALSE;
	    sp = &world->mutationmodels[sublocus-1];
	    for (i = 0; i < s->numsiterates; i++)
	      if (fabs(s->siterates[i] - sp->siterates[i]) < DBL_EPSILON)
		doprint=TRUE;
	  }
	if(doprint)
	  {
	    for (i = 0; i < s->numsiterates; i++)
	      {
		pdf_advance(&page_height);
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(left_margin, page_height,'L', "%4ld     %8ld       %9ld          %16.3f    %17.3f  %13.3f", locus + 1, sublocus + 1-sublocistart, i + 1, s->siterates[i],
			   s->siteprobs[i], 1.0 / s->lambda);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD */
		pretty_ua_pop(); /* TR */
	      }
	    if (s->numsiterates > 1)
	      pdf_advance(&page_height);
	  }
      }
    //*orig_page_height = page_height;
}


///
/// PDF version of print_variable_sites_summary() in data.c: how many columns
/// of each locus are polymorphic, and how many of those polymorphisms rest on
/// columns that are mostly missing data.
void pdf_print_variable_sites_summary(world_fmt * world, option_fmt *options, data_fmt * data)
{
  long locus;
  long printloci = data->loci;
  variable_sites_fmt r;
  variable_sites_fmt all;
  double c1 = left_margin + 90;   //sites
  double c2 = left_margin + 160;  //missing[%]
  double c3 = left_margin + 230;  //gene copies
  double c4 = left_margin + 300;  //variable
  double c5 = left_margin + 380;  //variable with high missing
  double c6 = left_margin + 450;  //variable with very high missing
  double page_width;
  if (!strchr (SEQUENCETYPES, options->datatype))
    return;
  memset (&all, 0, sizeof (variable_sites_fmt));
  pdf_print_section_title(&page_width, &page_height, "Variable sites per locus");
  /* PDF/UA: Sect around the body, the per-locus listing as a Table
     (one row-level cell per printed line) */
  pretty_ua_push(HPDF_UA_ROLE_SECT);
  pretty_ua_begin_content(page);
  pdf_advance(&page_height);
  pdf_printf(left_margin, page_height,'L',
	     "A site counts as variable when two or more of A,C,G,T are observed; '?', '-', '0',");
  pdf_advance(&page_height);
  pdf_printf(left_margin, page_height,'L',
	     "'N', 'X' and ambiguity codes count as missing data. The last two columns give the");
  pdf_advance(&page_height);
  pdf_printf(left_margin, page_height,'L',
	     "number of variable sites where more than %.0f%% resp. %.0f%% of the gene copies have no call.",
	     100.0 * VARSITE_MISSING_HIGH, 100.0 * VARSITE_MISSING_VERYHIGH);
  pdf_advance(&page_height);
  pdf_advance(&page_height);
  pretty_ua_suspend_content_same_page(page);
  pretty_ua_push(HPDF_UA_ROLE_TABLE);
  pretty_ua_push(HPDF_UA_ROLE_TR);
  pretty_ua_push(HPDF_UA_ROLE_TH);
  pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
  pretty_ua_begin_content(page);
  pdf_print_contents_at(left_margin, page_height,"Locus");
  pdf_printf_ralign(c1, page_height,"Sites");
  pdf_printf_ralign(c2, page_height,"Missing[%%]");
  pdf_printf_ralign(c3, page_height,"Gene copies");
  pdf_printf_ralign(c4, page_height,"Variable");
  pdf_printf_ralign(c5, page_height,">%.0f%% ?", 100.0 * VARSITE_MISSING_HIGH);
  pdf_printf_ralign(c6, page_height,">%.0f%% ?", 100.0 * VARSITE_MISSING_VERYHIGH);
  pretty_ua_end_content(page);
  pretty_ua_pop(); /* TH */
  pretty_ua_pop(); /* TR: header row */
  pdf_advance(&page_height);
  if (options->tersepdf && printloci > TEN)
    printloci = TEN;
  if (!options->printallvarsites && printloci > VARSITE_MAXPRINT)
    printloci = VARSITE_MAXPRINT;
  for (locus = 0; locus < data->loci; locus++)
    {
      double missperc;
      if (data->skiploci[locus])
	continue;
      survey_variable_sites (world, options, data, locus, &r);
      all.sites += r.sites;
      all.missing += r.missing;
      all.emptysites += r.emptysites;
      all.variable += r.variable;
      all.variable_highmissing += r.variable_highmissing;
      all.variable_veryhighmissing += r.variable_veryhighmissing;
      all.genecopies = r.genecopies;
      if (locus >= printloci)
	continue;
      missperc = (r.sites * r.genecopies > 0) ?
	100.0 * (double) r.missing / ((double) r.sites * (double) r.genecopies) : 0.0;
      pretty_ua_push(HPDF_UA_ROLE_TR);
      pretty_ua_push(HPDF_UA_ROLE_TD);
      pretty_ua_begin_content(page);
      pdf_printf(left_margin, page_height,'L',"%li", locus+1);
      pdf_printf_ralign(c1, page_height,"%li", r.sites);
      pdf_printf_ralign(c2, page_height,"%.2f", missperc);
      pdf_printf_ralign(c3, page_height,"%li", r.genecopies);
      pdf_printf_ralign(c4, page_height,"%li", r.variable);
      pdf_printf_ralign(c5, page_height,"%li", r.variable_highmissing);
      pdf_printf_ralign(c6, page_height,"%li", r.variable_veryhighmissing);
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* TD */
      pretty_ua_pop(); /* TR */
      pdf_advance(&page_height);
    }
  if (data->loci > printloci)
    {
      pretty_ua_push(HPDF_UA_ROLE_TR);
      pretty_ua_push(HPDF_UA_ROLE_TD);
      pretty_ua_begin_content(page);
      pdf_printf(left_margin, page_height,'L',"[only the first %li loci are shown]", printloci);
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* TD */
      pretty_ua_pop(); /* TR */
      pdf_advance(&page_height);
    }
  {
    double missperc = (all.sites * all.genecopies > 0) ?
      100.0 * (double) all.missing / ((double) all.sites * (double) all.genecopies) : 0.0;
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TD);
    pretty_ua_begin_content(page);
    pdf_printf(left_margin, page_height,'L',"All");
    pdf_printf_ralign(c1, page_height,"%li", all.sites);
    pdf_printf_ralign(c2, page_height,"%.2f", missperc);
    pdf_printf_ralign(c3, page_height,"%li", all.genecopies);
    pdf_printf_ralign(c4, page_height,"%li", all.variable);
    pdf_printf_ralign(c5, page_height,"%li", all.variable_highmissing);
    pdf_printf_ralign(c6, page_height,"%li", all.variable_veryhighmissing);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TD */
    pretty_ua_pop(); /* TR */
    pdf_advance(&page_height);
  }
  pretty_ua_pop(); /* TABLE */
  pretty_ua_resume_content_same_page(page);
  if (all.variable > 0)
    {
      pdf_printf(left_margin, page_height,'L',
		 "%.1f%% of all variable sites are poorly covered (>%.0f%% missing).",
		 100.0 * (double) all.variable_highmissing / (double) all.variable,
		 100.0 * VARSITE_MISSING_HIGH);
      pdf_advance(&page_height);
    }
  pdf_advance(&page_height);
  pretty_ua_end_content(page);
  pretty_ua_pop(); /* SECT */
}


void pdf_print_data_summary(world_fmt * world, option_fmt *options, data_fmt * data,
                            double *orig_page_height, double *orig_left_margin)
{
  boolean compressed=FALSE;
    long locus;
    long pop;
    long numind;
    long nummiss;
    char dstring[LINESIZE];
    char modelname[LINESIZE];
    char modelparam[LINESIZE];
    long *total;
    long *totalmiss;
    char *title = "Data summary";
    //    double w;
    //double page_height = *orig_page_height;
    //double left_margin = *orig_left_margin;
    double page_width;
    
    
    double col1 = left_margin + 300;
    double col2 = left_margin + 320;
    double col3 = left_margin + 400;
    
    
    total = (long *) mycalloc(data->loci,sizeof(long));
    totalmiss = (long *) mycalloc(data->loci,sizeof(long));
    // setup new page and title
    pdf_print_section_title(&page_width, &page_height, title);
    /* PDF/UA: one Sect around the body; the mutation model listing, the
       site rate table and the gene copies listing are nested Tables
       (Sect span suspended meanwhile), one row-level cell per line */
    pretty_ua_push(HPDF_UA_ROLE_SECT);
    pretty_ua_begin_content(page);
    set_datatype_string(options->datatype, dstring);
    if(options->prioralone)
      {
	pdf_print_contents_at(left_margin, page_height,"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
	pdf_advance(&page_height);
	pdf_print_contents_at(left_margin, page_height,"Program is using NO DATA -- running WITHOUT DATA\n");
	pdf_advance(&page_height);
	pdf_print_contents_at(left_margin, page_height,"Option: NODATA=yes is set, to run real data remove this option\n");
	pdf_advance(&page_height);
	pdf_print_contents_at(left_margin, page_height,"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
	pdf_advance(&page_height);
      }
    pdf_print_contents_at(left_margin, page_height,"Data file:");
    pdf_printf_right_next(left_margin, &page_height,"%s", options->infilename);
    pdf_print_contents_at(left_margin, page_height,"Datatype:");
    pdf_printf_right_next(left_margin, &page_height,"%s", dstring);
    if(dstring[0]=='M')
      {
	if(!data->has_repeats)
	  {
	    pdf_printf_right_next(left_margin, &page_height,"[Fragment length is translated to repeats]");
	  }
	else
	  {
	    if (dstring[0]=='M')
	      pdf_printf_right_next(left_margin, &page_height, "[Data was used as repeat-length information]\n");
	  }
      }
    if(options->has_datefile)
    {
        //fprintf (file, "Sample dates:          %s\n", world->datefile);
        pdf_print_contents_at(left_margin, page_height,"Sample dates:");
        pdf_printf_right_next(left_margin, &page_height,"%s", options->datefilename);
        
        //fprintf (file, "Generations per year:  %s\n", options->generation_year);
        pdf_print_contents_at(left_margin, page_height,"Generations per year:");
        pdf_printf_right_next(left_margin, &page_height,"%f", (double) options->generation_year);
        
        pdf_print_contents_at(left_margin, page_height,
                              options->mutationrate_peryear
                              ? "Mutation rate per generation (given per year):"
                              : "Mutation rate per generation:");
        for(locus=0; locus < options->mutationrate_numalloc; locus++)
        {
            pdf_printf_right_next(left_margin, &page_height,"%g",
                                  options->mutationrate_peryear
                                  ? options->mutationrate[locus] / options->generation_year
                                  : options->mutationrate[locus]);
        }
    }
    pdf_print_contents_at(left_margin, page_height,"Number of loci:");
    pdf_printf_right_next(left_margin, &page_height,"%li", data->loci);
    pdf_advance(&page_height);
    pdf_print_contents_at(left_margin, page_height,"Mutationmodel:");
    pdf_advance(&page_height);
    pretty_ua_suspend_content_same_page(page);
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pretty_ua_push(HPDF_UA_ROLE_TR);
    pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    pdf_print_contents_at(left_margin, page_height,"Locus");
    pdf_print_contents_at(left_margin+30, page_height,"Sublocus");
    pdf_print_contents_at(left_margin+90, page_height,"Mutationmodel");
    pdf_print_contents_at(left_margin+200, page_height,"Mutationmodel parameters");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH */
    pretty_ua_pop(); /* TR: header row */
    pdf_advance(&page_height);
    boolean terse = options->tersepdf;
    {
      char modelname0[LINESIZE];
      char modelparam0[LINESIZE];
      long sublocistart0 = world->sublocistarts[0];
      long sublociend0 = world->sublocistarts[1];
      long sublocus;
      boolean print_siterates = FALSE;
      boolean same_for_all_loci = TRUE;
      for(sublocus=sublocistart0; sublocus<sublociend0; sublocus++)
	{
	  if (world->mutationmodels[sublocus].numsiterates > 1)
	    print_siterates = TRUE;
	}
      for (locus=1; locus < data->loci; locus++)
	{
	  long   sublocistart = world->sublocistarts[locus];
	  long   sublociend = world->sublocistarts[locus+1];
	  if (sublociend - sublocistart != sublociend0 - sublocistart0)
	    same_for_all_loci = FALSE;
	  for(sublocus=sublocistart; sublocus<sublociend; sublocus++)
	    {
	      if (world->mutationmodels[sublocus].numsiterates > 1)
		print_siterates = TRUE;
	      if (same_for_all_loci)
		{
		  long sublocus0 = sublocistart0 + (sublocus - sublocistart);
		  get_mutationmodel_nameparam(modelname,modelparam, &world->mutationmodels[sublocus]);
		  get_mutationmodel_nameparam(modelname0,modelparam0, &world->mutationmodels[sublocus0]);
		  if (strcmp(modelname,modelname0)!=0 || strcmp(modelparam,modelparam0)!=0)
		    same_for_all_loci = FALSE;
		}
	    }
	}
      if (same_for_all_loci)
	{
	  for(sublocus=sublocistart0; sublocus<sublociend0; sublocus++)
	    {
	      get_mutationmodel_nameparam(modelname,modelparam, &world->mutationmodels[sublocus]);
	      pdf_advance(&page_height);
	      pretty_ua_push(HPDF_UA_ROLE_TR);
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_printf(left_margin, page_height,'L', "%6s     %8li           %-15.15s          %s\n","all",sublocus-sublocistart0+1,modelname,modelparam);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD */
	      pretty_ua_pop(); /* TR */
	    }
	  pdf_advance(&page_height);
	  pretty_ua_push(HPDF_UA_ROLE_TR);
	  pretty_ua_push(HPDF_UA_ROLE_TD);
	  pretty_ua_begin_content(page);
	  pdf_printf(left_margin, page_height,'L', "[same mutation model for all %li loci]\n", data->loci);
	  pretty_ua_end_content(page);
	  pretty_ua_pop(); /* TD */
	  pretty_ua_pop(); /* TR */
	}
      else
	{
	  long printloci = data->loci;
	  if(terse && data->loci > TEN)
	    {
	      printloci = TEN;
	      pdf_advance(&page_height);
	      pretty_ua_push(HPDF_UA_ROLE_TR);
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_printf(left_margin, page_height,'L', "Only the first 10 loci are shown\n");
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD */
	      pretty_ua_pop(); /* TR */
	    }
	  for (locus=0; locus < printloci; locus++)
	    {
	      long   sublocistart = world->sublocistarts[locus];
	      long   sublociend = world->sublocistarts[locus+1];
	      for(sublocus=sublocistart;sublocus<sublociend;sublocus++)
		{
		  get_mutationmodel_nameparam(modelname,modelparam, &world->mutationmodels[sublocus]);
		  pdf_advance(&page_height);
		  pretty_ua_push(HPDF_UA_ROLE_TR);
		  pretty_ua_push(HPDF_UA_ROLE_TD);
		  pretty_ua_begin_content(page);
		  pdf_printf(left_margin, page_height,'L', "%6li     %8li           %-15.15s          %s\n",locus+1,sublocus-sublocistart+1,modelname,modelparam);
		  pretty_ua_end_content(page);
		  pretty_ua_pop(); /* TD */
		  pretty_ua_pop(); /* TR */
		}
	    }
	  if (data->loci > printloci)
	    {
	      pdf_advance(&page_height);
	      pretty_ua_push(HPDF_UA_ROLE_TR);
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_printf(left_margin, page_height,'L', "[only the first %li loci are shown]\n", printloci);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD */
	      pretty_ua_pop(); /* TR */
	    }
	}
      pretty_ua_pop(); /* TABLE: Mutationmodel */
      pretty_ua_resume_content_same_page(page);
      if (print_siterates)
	{
	  compressed = (data->loci > TEN);
	  pdf_advance(&page_height);
	  pdf_advance(&page_height);
	  /* pdf_print_ratetbl() draws Caption/TR rows into this Table */
	  pretty_ua_suspend_content_same_page(page);
	  pretty_ua_push(HPDF_UA_ROLE_TABLE);
	  if(compressed)
	    pdf_print_ratetbl (world, options, 0, 'C');
	  else
	    pdf_print_ratetbl (world, options, 0, 'A');
	  for(locus=1; locus< data->loci; locus++)
	    {
	      if(compressed)
		pdf_print_ratetbl (world, options, locus, 'G');
	      else
		pdf_print_ratetbl (world, options, locus, 'F');
	    }
	  pretty_ua_pop(); /* TABLE: site rate variation */
	  pretty_ua_resume_content_same_page(page);
	  pdf_advance(&page_height);
	}
    }
    pdf_advance(&page_height);
    {
      boolean fromcounts;
      const double invar = snp_invariants_added(world, data, options, &fromcounts);
      if (invar > 0.0)
	{
	  pdf_printf(left_margin, page_height,'L', "[%s: on average %.0f invariant sites per locus are added to the SNPs]\n",
		     fromcounts ? "#*freq base counts of the infile" : "snp-invariants", invar / data->loci);
	  pdf_advance(&page_height);
	}
    }
    
    if(options->randomsubset > 0)
    {
      pdf_advance(&page_height);
      pdf_print_contents_at(left_margin, page_height,"Data set was subsampled: used a random sample of size: ");
      pdf_printf_right_next(left_margin, &page_height,"%li", options->randomsubset);
    }
    pdf_advance(&page_height);
    //print gene copies per population and locus
    if (!(!strchr (SEQUENCETYPES, options->datatype) && options->datatype!='@'))
      {
	/* PDF/UA: rows that end in pdf_printf_right_next() draw the same
	   text with pdf_printf_right() and advance after the row is
	   closed, so a page break never splits a cell */
	pretty_ua_suspend_content_same_page(page);
	pretty_ua_push(HPDF_UA_ROLE_TABLE);
	pretty_ua_push(HPDF_UA_ROLE_TR);
	pretty_ua_push(HPDF_UA_ROLE_TH);
	pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
	pretty_ua_begin_content(page);
	pdf_print_contents_at(left_margin, page_height,"Population");
	pdf_print_contents_at(col1, page_height,"Locus");
	pdf_print_contents_at(col3, page_height, "Gene copies");
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* TH */
	pretty_ua_pop(); /* TR: header row 1 */
	pdf_advance(&page_height);
	if (!strchr (SEQUENCETYPES, options->datatype))
	  {
	    pretty_ua_push(HPDF_UA_ROLE_TR);
	    pretty_ua_push(HPDF_UA_ROLE_TH);
	    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
	    pretty_ua_begin_content(page);
	    pdf_print_contents_at(col3, page_height,"data");
	    pdf_printf_right((double) HPDF_Page_GetWidth(page) - left_margin, page_height,"(missing)");
	    pretty_ua_end_content(page);
	    pretty_ua_pop(); /* TH */
	    pretty_ua_pop(); /* TR: header row 2 */
	    pdf_advance(&page_height);
	  }

	for (pop = 0; pop < data->numpop; pop++)
	  {
	    boolean pop_homogeneous = TRUE;
	    long pop_numind = -1;
	    long pop_nummiss = -1;
	    for(locus=0; locus< data->loci; locus++)
	      {
		if (!strchr (SEQUENCETYPES, options->datatype) && options->datatype !='@')
		  {
		    nummiss = find_missing(data,pop,locus);
		    numind = data->numalleles[pop][locus] - nummiss;
		  }
		else
		  {
		    nummiss = 0;
		    numind = data->numind[pop][locus];
		  }
		if (pop_numind == -1)
		  {
		    pop_numind = numind;
		    pop_nummiss = nummiss;
		  }
		else if (numind != pop_numind || nummiss != pop_nummiss)
		  {
		    pop_homogeneous = FALSE;
		  }
		total[locus] += numind;
		totalmiss[locus] += nummiss;
	      }
	    if (pop_homogeneous)
	      {
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(left_margin, page_height,'L', "%li %s", options->newpops[pop], data->popnames[pop]);
		pdf_printf_ralign(col2, page_height,"all");
		pdf_printf_ralign(col3, page_height,"%li", pop_numind);
		if (!strchr (SEQUENCETYPES, options->datatype) && options->datatype !='@')
		  pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin+10), page_height,"(%li)", pop_nummiss);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(left_margin, page_height, 'L', "    [same for all %li loci]", data->loci);
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
	      }
	    else
	      {
		long printloci = data->loci;
		if (terse && data->loci > TEN)
		  printloci = TEN;
		pretty_ua_push(HPDF_UA_ROLE_TR);
		pretty_ua_push(HPDF_UA_ROLE_TD);
		pretty_ua_begin_content(page);
		pdf_printf(left_margin, page_height,'L', "%li %s", options->newpops[pop], data->popnames[pop]);
		pdf_printf_ralign(col2, page_height,"1");
		if (!strchr (SEQUENCETYPES, options->datatype) && options->datatype !='@')
		  {
		    nummiss = find_missing(data,pop,0);
		    numind = data->numalleles[pop][0] - nummiss;
		    pdf_printf_ralign(col3, page_height,"%li",numind);
		    pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin+10), page_height,"(%li)", nummiss);
		  }
		else
		  {
		    numind = data->numind[pop][0];
		    pdf_printf_ralign(col3, page_height,"%li", numind);
		  }
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* TD */
		pretty_ua_pop(); /* TR */
		pdf_advance(&page_height);
		for(locus=1; locus< printloci; locus++)
		  {
		    pretty_ua_push(HPDF_UA_ROLE_TR);
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    if (!strchr (SEQUENCETYPES, options->datatype) && options->datatype !='@')
		      {
			nummiss = find_missing(data,pop,locus);
			numind = data->numalleles[pop][locus] - nummiss;
			pdf_printf_ralign(col2, page_height,"%li",locus+1);
			pdf_printf_ralign(col3, page_height,"%li",numind);
			pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin+10), page_height,"(%li)", nummiss);
		      }
		    else
		      {
			numind = data->numind[pop][locus];
			pdf_printf_ralign(col2, page_height,"%li",locus+1);
			pdf_printf_ralign(col3, page_height,"%li",numind);
		      }
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD */
		    pretty_ua_pop(); /* TR */
		    pdf_advance(&page_height);
		  }
		if (data->loci > printloci)
		  {
		    pretty_ua_push(HPDF_UA_ROLE_TR);
		    pretty_ua_push(HPDF_UA_ROLE_TD);
		    pretty_ua_begin_content(page);
		    pdf_printf(left_margin, page_height,'L',"[only the first %li loci are shown]", printloci);
		    pretty_ua_end_content(page);
		    pretty_ua_pop(); /* TD */
		    pretty_ua_pop(); /* TR */
		    pdf_advance(&page_height);
		  }
	      }
	  }
	{
	  boolean total_homogeneous = TRUE;
	  long printloci = data->loci;
	  for(locus=1; locus< data->loci; locus++)
	    {
	      if (total[locus] != total[0] || totalmiss[locus] != totalmiss[0])
		total_homogeneous = FALSE;
	    }
	  if (total_homogeneous)
	    {
	      pretty_ua_push(HPDF_UA_ROLE_TR);
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_printf(left_margin, page_height, 'L', "Total of all populations");
	      pdf_printf_ralign(col2, page_height,"all");
	      pdf_printf_ralign(col3, page_height,"%li",total[0]);
	      if (!strchr (SEQUENCETYPES, options->datatype))
		pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin+10), page_height,"(%li)", totalmiss[0]);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD */
	      pretty_ua_pop(); /* TR */
	      pdf_advance(&page_height);
	      pretty_ua_push(HPDF_UA_ROLE_TR);
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_printf(left_margin, page_height, 'L', "    [same for all %li loci]", data->loci);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TD */
	      pretty_ua_pop(); /* TR */
	      pdf_advance(&page_height);
	    }
	  else
	    {
	      if (terse && data->loci > TEN)
		printloci = TEN;
	      pretty_ua_push(HPDF_UA_ROLE_TR);
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_begin_content(page);
	      pdf_printf(left_margin, page_height, 'L', "Total of all populations");
	      pdf_printf_ralign(col2, page_height,"1");
	      pdf_printf_ralign(col3, page_height,"%li",total[0]);
	      if (!strchr (SEQUENCETYPES, options->datatype))
		{
		  pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin+10), page_height,"(%li)", totalmiss[0]);
		  pretty_ua_end_content(page);
		  pretty_ua_pop(); /* TD */
		  pretty_ua_pop(); /* TR */
		  pdf_advance(&page_height);
		  for(locus=1; locus< printloci; locus++)
		    {
		      pretty_ua_push(HPDF_UA_ROLE_TR);
		      pretty_ua_push(HPDF_UA_ROLE_TD);
		      pretty_ua_begin_content(page);
		      pdf_printf_ralign(col2, page_height,"%li",locus+1);
		      pdf_printf_ralign(col3, page_height,"%li",total[locus]);
		      pdf_printf_right((double) HPDF_Page_GetWidth(page) - (left_margin+10), page_height,"(%li)", totalmiss[locus]);
		      pretty_ua_end_content(page);
		      pretty_ua_pop(); /* TD */
		      pretty_ua_pop(); /* TR */
		      pdf_advance(&page_height);
		    }
		}
	      else
		{
		  pretty_ua_end_content(page);
		  pretty_ua_pop(); /* TD */
		  pretty_ua_pop(); /* TR */
		  pdf_advance(&page_height);
		  for(locus=1; locus< printloci; locus++)
		    {
		      pretty_ua_push(HPDF_UA_ROLE_TR);
		      pretty_ua_push(HPDF_UA_ROLE_TD);
		      pretty_ua_begin_content(page);
		      pdf_printf_ralign(col2, page_height,"%li",locus+1);
		      pdf_printf_ralign(col3, page_height,"%li",total[locus]);
		      pretty_ua_end_content(page);
		      pretty_ua_pop(); /* TD */
		      pretty_ua_pop(); /* TR */
		      pdf_advance(&page_height);
		    }
		}
	      if (data->loci > printloci)
		{
		  pretty_ua_push(HPDF_UA_ROLE_TR);
		  pretty_ua_push(HPDF_UA_ROLE_TD);
		  pretty_ua_begin_content(page);
		  pdf_printf(left_margin, page_height,'L',"[only the first %li loci are shown]", printloci);
		  pretty_ua_end_content(page);
		  pretty_ua_pop(); /* TD */
		  pretty_ua_pop(); /* TR */
		  pdf_advance(&page_height);
		}
	    }
	}
	pretty_ua_pop(); /* TABLE: gene copies */
	pretty_ua_resume_content_same_page(page);
      }
    pdf_advance(&page_height);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* SECT */
    pdf_print_variable_sites_summary(world, options, data);
    myfree(total);
    myfree(totalmiss);
    *orig_page_height = page_height;
    *orig_left_margin = left_margin;
}

///
// \param[in] *fmt format string identical to a fomrat string in printf()
/// \returns int returns the number of elements by counting the %
int count_elements(char *fmt)
{
    int element;
    int count = 0;
    for(element=0; element < (int) strlen(fmt); element++)
    {
        if(fmt[element]=='%')
            count++;
    }
    return count;
}


//
// Print  a line in a table in the PDF file at a specific height on the page and with a given width
// \param *page_height gets modified by this function, page_height specifies the Y coordinate
// \param *width contains a list of doubleing points numbers that specify the columns, negative numbers
// mean left-adjusted and positive numbers are right-adjusted
// \param *fmt format string identical to printf (number % needs to match the element in width)
// \param ...  parameters to print
void pdf_print_tableline(double *width, char *fmt, ...)
{
    boolean start=FALSE;
    boolean stop=FALSE;
    char fmtval;
    char this_fmt[LINESIZE];
    long ival;
    va_list ap;
    double dval;
    long fmti=0;
    char cval, *sval;
    double y = page_height;
    long ii=0;
    boolean left_aligned=FALSE;
    double offset = 55;
    va_start(ap, fmt);
    while (*fmt)
    {
        if(*fmt == '%')
        {
            if(width[ii] <= EPSILON)
            {
                left_aligned = TRUE;
                offset = 55 - width[ii++];
            }
            else
            {
                left_aligned = FALSE;
                offset = 55 + width[ii++];
            }
            
            start = TRUE;
            fmt++;
            this_fmt[0] = '%';
            fmti = 1;
            continue;
        }
        else
        {
            switch(*fmt)
            {
                case 'c':                       /* string */
                    stop = TRUE;
                    fmtval = 'c';
                    cval = (char) va_arg(ap, int);
                    this_fmt[fmti++] = fmtval;
                    this_fmt[fmti] = '\0';
                    if(left_aligned)
                        pdf_printf(offset, y, 'L', this_fmt, cval);
                    else
                        pdf_printf_ralign(offset, y,this_fmt, cval);
                    break;
                case 's':                       /* string */
                    stop = TRUE;
                    fmtval = 's';
                    sval = va_arg(ap, char *);
                    this_fmt[fmti++] = fmtval;
                    this_fmt[fmti] = '\0';
                    if(left_aligned)
                        pdf_printf(offset, y,'L', this_fmt, sval);
                    else
                        pdf_printf_ralign(offset, y,this_fmt, sval);
                    break;
                case 'i':                       /* int */
                    stop = TRUE;
                    fmtval = 'i';
                    ival = va_arg(ap, int);
                    this_fmt[fmti++] = fmtval;
                    this_fmt[fmti] = '\0';
                    if(left_aligned)
                        pdf_printf(offset, y,'L', this_fmt, ival);
                    else
                        pdf_printf_ralign(offset, y,this_fmt, ival);
                    break;
                case 'f':                       /* char */
                    stop = TRUE;
                    fmtval = 'f';
                    dval = va_arg(ap, double);
                    this_fmt[fmti++] = fmtval;
                    this_fmt[fmti] = '\0';
                    if(left_aligned)
                        pdf_printf(offset, y,'L', this_fmt, dval);
                    else
                        pdf_printf_ralign(offset, y,this_fmt, dval);
                    break;
                case '\n':
                    pdf_advance(&y);
                    break;
            }
            if(start)
            {
                if(!stop)
                {
                    if(strchr("1234567890.", *fmt)!=NULL)
                        this_fmt[fmti++] = *fmt;
                    if(*fmt == '-')
                        left_aligned = TRUE;
                }
                else
                {
                    start = FALSE;
                    stop = FALSE;
                }
            }
            fmt++;
        }
    }
    va_end(ap);
}


void pdf_print_allelelegend(double *column_width, long loci)
{
    long locus;
    char stemp[LINESIZE];
    HPDF_UA_StructElem tr_elem;
    HPDF_UA_StructElem cell_elem;
    mysnprintf(stemp,LINESIZE, "%-s", (loci == 1 ? "locus" : "loci "));
    if (ua_repeat_header)
    {
        pretty_ua_begin_artifact(page);
        pdf_printf(column_width[0], page_height, 'L', "Indiv.");
        for(locus=1; locus < loci+1; locus++)
        {
            pdf_printf(column_width[locus], page_height, 'L', "%li",locus);
            if(column_width[locus+1]<column_width[locus])
                pdf_advance(&page_height);
        }
        pretty_ua_end_artifact(page);
        return;
    }
    tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
    (void) tr_elem;
    cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
    pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
    pretty_ua_begin_content(page);
    
    pdf_printf(column_width[0], page_height, 'L', "Indiv.");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* TH: corner cell */
    for(locus=1; locus < loci+1; locus++)
    {
        cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        pretty_ua_begin_content(page);
        pdf_printf(column_width[locus], page_height, 'L', "%li",locus);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: locus column header */
        if(column_width[locus+1]<column_width[locus])
        {
            pdf_advance(&page_height);
        }
    }
    pretty_ua_pop(); /* TR: legend header row */
}

#define NOTFIRSTDATAPAGE (boolean) 0
#define FIRSTDATAPAGE (boolean) 1
///
/// print data header for allelic or sequence data
void pdf_print_dataheader (boolean first, char *title, double *column_width, long pop, world_fmt * world,
                      option_fmt * options, data_fmt * data)
{

    double w;
    double page_width;
    //double left_margin = 55;
    /* PDF/UA: one TABLE per population (a Table may have only one
       Caption); callers pop the last TABLE. The population a call belongs
       to is remembered here, so a continuation page of the same
       population repeats the name as a row instead of a new Caption. */
    static long ua_table_pop = -1;
    boolean new_population;
    long i;

    new_population = (boolean) (first || pop != ua_table_pop);
    ua_table_pop = pop;
    // setup new page and title
    if(first)
    {
        pdf_new_page("");
        HPDF_Page_SetFontAndSize (page, helvob, 18.0);
        w = (double) HPDF_Page_TextWidth(page, title);
        page_height = (double) HPDF_Page_GetHeight(page) - 75.0;
        page_width = (double) HPDF_Page_GetWidth(page);
        page_height -= 20.;
        pretty_ua_push(HPDF_UA_ROLE_H2);
        pretty_ua_begin_content(page);
        pdf_print_contents_at((page_width - w)/2, page_height, title);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* H2 */
        HPDF_Page_SetRGBStroke(page, 0, 0, 0);
        page_height -= 20.;
        pretty_ua_begin_artifact(page);
        pdf_draw_line(50, page_height, page_width-50, page_height);
        pretty_ua_end_artifact(page);
        page_height -= 20.;
        HPDF_Page_SetFontAndSize (page, helv, 10.0);
    }
    else
    {
        pdf_advance(&page_height);
        page_width = (double) HPDF_Page_GetWidth(page);
        pretty_ua_begin_artifact(page);
        pdf_draw_line(50, page_height, page_width-50, page_height);
        pretty_ua_end_artifact(page);
        pdf_advance(&page_height);
    }
    if (new_population)
    {
        if (!first)
            pretty_ua_pop(); /* TABLE: previous population */
        pretty_ua_push(HPDF_UA_ROLE_TABLE);
        pretty_ua_push(HPDF_UA_ROLE_CAPTION);
        pretty_ua_begin_content(page);
        { char capt_[LINESIZE]; mysnprintf(capt_, LINESIZE, "%-s", data->popnames[pop]); pdf_print_contents_at(left_margin, page_height, capt_); }
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* CAPTION: population name */
        pdf_advance(&page_height); /* after the caption/header cell is closed */
    }
    else
    {
        /* continuation page: the repeated population name and column
           header are pagination artifacts */
        pretty_ua_begin_artifact(page);
        { char capt_[LINESIZE]; mysnprintf(capt_, LINESIZE, "%-s", data->popnames[pop]); pdf_print_contents_at(left_margin, page_height, capt_); }
        pretty_ua_end_artifact(page);
        pdf_advance(&page_height);
    }
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
    if (!strchr (SEQUENCETYPES, options->datatype))
    {
        ua_repeat_header = !new_population;
        pdf_print_allelelegend(column_width, world->loci);
        ua_repeat_header = FALSE;
    }
    //    else
    //    pdf_print_seqlegend(left_margin, page_height, world->loci);

    pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    pdf_advance(&page_height);
}



///
/// print the allele typ data in diploid format
// \param page_width page width
// \param page_height is manipulated and is always at the actual y coordinate on the page
// \param[in] margin is the margin that is used, either left or right margin
// \param[in] world contains all main data structures
// \param[in] data  contains all the biological data structures
// \param[in] options cintains all option structures
void pdf_print_alleledata (double margin, world_fmt * world, data_fmt * data, option_fmt * options)
{
    long top, ii;
    long pop, ind, locus;
    char stemp[LINESIZE];
    double w;
    double * column_width = (double *) mycalloc(world->loci+2, sizeof(double));
    double pixel;
    double total;
    double oldpage_height;
    double page_width = (double) HPDF_Page_GetWidth(page);
    
    // calculate column width for indvidual name and each locus
    // we use a cummulative sum to set the x-coord just right without further
    // calculations
    for (locus = 0; locus < data->loci; locus++)
    {
        for (pop = 0; pop < data->numpop; pop++)
        {
            if(options->randomsubset > 0 && options->randomsubset < data->numind[pop][locus])
            {
                top = options->randomsubset;
            }
            else
            {
                top = data->numind[pop][locus];
            }
            
            for (ii = 0; ii < top; ii++)
            {
                ind = data->shuffled[pop][locus][ii];
                
                w = (double)( 5. + (double) (strlen (data->yy[pop][ind][locus][0][0]) +
                                           strlen (data->yy[pop][ind][locus][1][0])));
                if(column_width[locus+2] < w)
                    column_width[locus+2] = w;
            }
        }
    }
    // calculate columnwidth for in page units for individual name and locus column
    // the listing uses a smaller font so that more loci fit on a line
    HPDF_Page_SetFontAndSize (page, helv, ALLELEDATA_FONTSIZE);
    column_width[1] = 5.0 + (double) (mysnprintf(stemp,LINESIZE, "%-*.*s", (int) options->nmlength,
					    (int) options->nmlength, data->indnames[0][0][0]));
    w = (double) HPDF_Page_TextWidth(page, stemp);
    pixel = w / options->nmlength;
    column_width[0] = margin;
    column_width[1] = margin + w + 2.0 * pixel;
    total = margin + w + 2.0 * pixel;
    /* column_width[locus+1] is where locus starts; a locus that would cross
       the right border starts the next line */
    for (locus = 0; locus < data->loci; locus++)
    {
        double lw = column_width[locus+2] * pixel;
        if(locus > 0 && total + lw > (page_width - 55))
            total = margin;
        column_width[locus+1] = total;
        total += lw;
        column_width[locus+2] = total;
    }
    
    for (pop = 0; pop < data->numpop; pop++)
    {
        HPDF_Page_SetFontAndSize (page, helv, 10.0); /* header labels as on the first page */
        if(pop==0)
            pdf_print_dataheader (FIRSTDATAPAGE, "Allelic data", column_width, pop, world, options, data);
        else
            pdf_print_dataheader (NOTFIRSTDATAPAGE, "Allelic data", column_width, pop, world, options, data);
        HPDF_Page_SetFontAndSize (page, helv, ALLELEDATA_FONTSIZE);
        
        for (ind = 0; ind < data->numind[pop][0]; ind++)
        {
            HPDF_UA_StructElem tr_elem = pretty_ua_push(HPDF_UA_ROLE_TR);
            HPDF_UA_StructElem cell_elem;
            (void) tr_elem;
            cell_elem = pretty_ua_push(HPDF_UA_ROLE_TH);
            pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
            pretty_ua_begin_content(page);
            pdf_printf(column_width[0], page_height, 'L', "%-*.*s", (int) options->nmlength,
                       (int) options->nmlength, data->indnames[pop][ind][0]);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TH: individual name */
            for (locus = 0; locus < data->loci; locus++)
            {
                cell_elem = pretty_ua_push(HPDF_UA_ROLE_TD);
                pretty_ua_begin_content(page);
                pdf_printf(column_width[locus+1], page_height, 'L', " %s.%-s",
                           data->yy[pop][ind][locus][0][0],
                           data->yy[pop][ind][locus][1][0]);
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TD: locus value */
                if(column_width[locus+2]<column_width[locus+1])
                {
                    pdf_advance(&page_height);
                }
            }
            pretty_ua_pop(); /* TR: individual row */
            oldpage_height = page_height;
            pdf_advance(&page_height);
            if(oldpage_height < page_height)
            {
                HPDF_Page_SetFontAndSize (page, helv, 10.0);
                pdf_print_dataheader (NOTFIRSTDATAPAGE, "Allelic data", column_width, pop, world, options, data);
                HPDF_Page_SetFontAndSize (page, helv, ALLELEDATA_FONTSIZE);
            }
            
        }
    }
    pretty_ua_pop(); /* TABLE */
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    myfree(column_width);
}




///
/// estimated sequencing error rates in the PDF report (the outfile table of
/// seqerror_report()): per locus and over all loci, mean, standard deviation
/// and number of recorded samples for each nucleotide or the combined rate
void pdf_seqerror_report(world_fmt *world)
{
    const boolean combined = world->seqerrorcombined;
    const long nn = combined ? 1 : 4;
    const char nuc[4] = {'A', 'C', 'G', 'T'};
    char title[] = "Estimation of sequencing error";
    char **header;
    char ***elements;
    double page_width;
    long rows = (world->loci + 1) * nn;
    long locus, k, i, r = 0;
    MYREAL amean[4], astd[4];
    long an[4];
    for (k = 0; k < nn; k++)
        onepass_mean_std_start(&amean[k], &astd[k], &an[k]);
    charvec2d(&header, 5, STRSIZE);
    mysnprintf(header[0], STRSIZE, "Locus");
    mysnprintf(header[1], STRSIZE, "Nucleotide");
    mysnprintf(header[2], STRSIZE, "Mean");
    mysnprintf(header[3], STRSIZE, "Std. dev.");
    mysnprintf(header[4], STRSIZE, "Samples");
    elements = (char ***) mycalloc(rows, sizeof(char **));
    for (i = 0; i < rows; i++)
        charvec2d(&elements[i], 5, STRSIZE);
    for (locus = 0; locus < world->loci; locus++)
    {
        for (k = 0; k < nn; k++)
        {
            MYREAL mean, std;
            long n;
            onepass_mean_std_start(&mean, &std, &n);
            for (i = 0; i < world->seqerrorratesnum[locus]; i++)
            {
                MYREAL e = world->seqerrorrates[locus][i * nn + k];
                onepass_mean_std_calc(&mean, &std, &n, e);
                onepass_mean_std_calc(&amean[k], &astd[k], &an[k], e);
            }
            onepass_mean_std_end(&mean, &std, &n);
            mysnprintf(elements[r][0], STRSIZE, "%li", locus + 1);
            mysnprintf(elements[r][1], STRSIZE, "%c", combined ? 'N' : nuc[k]);
            mysnprintf(elements[r][2], STRSIZE, "%.6f", (double) mean);
            mysnprintf(elements[r][3], STRSIZE, "%.6f", (double) std);
            mysnprintf(elements[r][4], STRSIZE, "%li", n);
            r++;
        }
    }
    for (k = 0; k < nn; k++)
    {
        onepass_mean_std_end(&amean[k], &astd[k], &an[k]);
        mysnprintf(elements[r][0], STRSIZE, "All");
        mysnprintf(elements[r][1], STRSIZE, "%c", combined ? 'N' : nuc[k]);
        mysnprintf(elements[r][2], STRSIZE, "%.6f", (double) amean[k]);
        mysnprintf(elements[r][3], STRSIZE, "%.6f", (double) astd[k]);
        mysnprintf(elements[r][4], STRSIZE, "%li", an[k]);
        r++;
    }
    left_margin = 55;
    pdf_print_section_title(&page_width, &page_height, title);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    pdf_advance(&page_height);
    pdf_table2(5, (int) rows, header, NULL, elements, NULL, 2, 30.0);
    pdf_advance(&page_height);
    for (i = 0; i < rows; i++)
        free_charvec2d(elements[i]);
    myfree(elements);
    free_charvec2d(header);
}

/// note in place of the sequence data listing (the outfile has it)
void pdf_print_seqdata_note (world_fmt * world, data_fmt * data)
{
    double page_width;
    long pop, locus;
    long sites = 0;
    long ind = 0;
    (void) world;
    for (locus = 0; locus < data->loci; locus++)
        sites += data->totalsites != NULL ? data->totalsites[locus] : 0;
    for (pop = 0; pop < data->numpop; pop++)
        ind += data->numind[pop][0];
    left_margin = 55;
    pdf_print_section_title(&page_width, &page_height, "Sequence data");
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    pretty_ua_push(HPDF_UA_ROLE_P);
    pretty_ua_begin_content(page);
    pdf_printf(left_margin, page_height, 'L', "%li individuals, %li loci, %li sites.", ind, data->loci, sites);
    pdf_advance(&page_height);
    pdf_printf(left_margin, page_height, 'L', "The sequences are not listed in the PDF report; the outfile lists them (print-data=YES).");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* P */
    pdf_advance(&page_height);
}

void
pdf_print_data (world_fmt * world, option_fmt * options, data_fmt * data)
{
    if (options->printdata)
    {
        switch (options->datatype)
        {
            case 'a':
            case 'b':
            case 'm':
                pdf_print_alleledata (left_margin, world, data, options);
                break;
            case 's':
            case 'n':
            case 'h':
            case 'u':
            case 'f':
                /* sequence listings run to hundreds of pages: only the
                   outfile lists them */
                pdf_print_seqdata_note (world, data);
                break;
            case '@':
                warning("PDF-printing of mixed data is not implemented ,yet\n");
                break;
        }
    }
}



void pdf_print_sequence(double right_margin, data_fmt *data, long locus, long pop, long ind)
{
    long site;
    double w = 0.;
    double wtot = 0.;
    char stemp[LINESIZE];
    //    w = 60.;
    w = 6.;
    /* PDF/UA: called by pdf_print_seqdata() with TR > TD (sequence) open
       and its content span begun. */
    for(site=0; site < data->seq[0]->sites[locus]; site+=1)
    {
        //        mysnprintf(stemp,LINESIZE,"%-10.10s", data->yy[pop][ind][locus][0][site]);
        mysnprintf(stemp,LINESIZE,"%1s", data->yy[pop][ind][locus][0][site]);
        HPDF_Page_SetFontAndSize (page, cour, 9.0);
        pdf_print_contents_at(left_margin + wtot, page_height, stemp);
        wtot += w;
        if((left_margin + wtot + w) > right_margin)
        {
            wtot = 0;
            if (page_height - LINESTRETCH < 55.)
            {
                /* pdf_advance() will start a new page: close this row
                   first and continue in a fresh row (empty name and locus
                   cells), so no row gets a second sequence cell */
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TD: sequence (part on this page) */
                pretty_ua_pop(); /* TR */
                pdf_advance(&page_height);
                pretty_ua_push(HPDF_UA_ROLE_TR);
                pretty_ua_push(HPDF_UA_ROLE_TH);
                pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
                pretty_ua_pop(); /* TH: empty placeholder (name) */
                pretty_ua_push(HPDF_UA_ROLE_TD);
                pretty_ua_pop(); /* TD: empty placeholder (locus) */
                pretty_ua_push(HPDF_UA_ROLE_TD);
                pretty_ua_begin_content(page);
            }
            else
            {
                pdf_advance(&page_height);
            }
        }
    }
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
}

void pdf_print_seqdata (double margin, world_fmt * world, data_fmt * data, option_fmt * options)
{
    long *top;
    long ii;
    long pop, ind, locus=0;
    char stemp[LINESIZE];
    double w;
    double * column_width = (double *) mycalloc(world->loci+2, sizeof(double));
    //xcode   double pixel;
    double oldpage_height;
    double page_width = (double) HPDF_Page_GetWidth(page);
    top = (long *) mycalloc((data->loci * data->numpop),sizeof(long));
    // calculate columnwidth for in page units for individual name and locus column
    column_width[1] = 1.0 + (double) (mysnprintf(stemp,LINESIZE, "%-*.*s", (int) options->nmlength,
					      (int) options->nmlength, data->indnames[0][0][0]));
    w = (double) HPDF_Page_TextWidth(page, stemp);
    //xcode pixel = w / options->nmlength;
    column_width[0] = margin;
    column_width[1] = margin + w;
    column_width[2] = margin + w + (double) 10;
    long maxtop = 0;
    for (pop = 0; pop < data->numpop; pop++)
    {
        for(locus=0;locus<data->loci;locus++)
        {
            top[pop*data->loci + locus] = max_shuffled_individuals(options, data, pop, locus);
            if(maxtop < top[locus])
                maxtop = top[locus];
        }
    }
    for (pop = 0; pop < data->numpop; pop++)
    {
        if(pop==0)
            pdf_print_dataheader (FIRSTDATAPAGE, "Sequence data", column_width, pop, world, options, data);
        else
            pdf_print_dataheader (NOTFIRSTDATAPAGE,  "Sequence data", column_width, pop, world, options, data);

        for (ii = 0; ii < maxtop; ii++)
        {
	  /* PDF/UA: one TR (name TH, locus TD, sequence TD) per locus line;
	     the name is drawn only in the individual's first row, later rows
	     get an empty name cell */
	  boolean row_open = FALSE;
	  if(ii>=top[pop * data->loci])
	    {
	      continue;
	    }
	  else
	    {
	      ind = data->shuffled[pop][0][ii];
	      pretty_ua_push(HPDF_UA_ROLE_TR);
	      row_open = TRUE;
	      pretty_ua_push(HPDF_UA_ROLE_TH);
	      pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
	      pretty_ua_begin_content(page);
	      pdf_printf(column_width[0], page_height, 'L', "%-*.*s", (int) options->nmlength,
			 (int) options->nmlength, data->indnames[pop][ind][0]);
	      pretty_ua_end_content(page);
	      pretty_ua_pop(); /* TH: individual name */
	    }
	  for (locus = 0; locus < data->loci; locus++)
            {
                if(ii>=top[pop * data->loci + locus])
                {
                    continue;
                }
                else
                {
                    ind = data->shuffled[pop][locus][ii];
                    if (!row_open)
                    {
                        pretty_ua_push(HPDF_UA_ROLE_TR);
                        pretty_ua_push(HPDF_UA_ROLE_TH);
                        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
                        pretty_ua_pop(); /* TH: empty placeholder (name) */
                    }
                    row_open = FALSE;
                    pretty_ua_push(HPDF_UA_ROLE_TD);
                    pretty_ua_begin_content(page);
                    pdf_printf(column_width[1], page_height, 'L', "%li",locus+1);
                    pretty_ua_end_content(page);
                    pretty_ua_pop(); /* TD: locus number */
                    pretty_ua_push(HPDF_UA_ROLE_TD);
                    pretty_ua_begin_content(page);
                    pdf_print_sequence( page_width - 55, data, locus, pop, ind);
                    pretty_ua_end_content(page);
                    pretty_ua_pop(); /* TD: sequence */
                    pretty_ua_pop(); /* TR */
                    pdf_advance(&page_height);
                }
            }
	  if (row_open)
	    {
	      /* not reached: locus 0 is always drawn when the name is */
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_pop();
	      pretty_ua_push(HPDF_UA_ROLE_TD);
	      pretty_ua_pop();
	      pretty_ua_pop(); /* TR */
	    }
            oldpage_height = page_height;
            pdf_advance(&page_height);
            pdf_advance(&page_height);
            if(oldpage_height < page_height)
                pdf_print_dataheader (NOTFIRSTDATAPAGE,  "Sequence data", column_width, pop, world, options, data);
        }
    }
    pretty_ua_pop(); /* TABLE: last population */
    myfree(column_width);
    myfree(top);
}

//void format_helper_vec(atl_fmt *atl, long pop, long locus, long maxrep, long numpop, long *fmt_vector)
//{
//  for (i=0; i < atl.params; i++)
//}

void format_helper(MYREAL * matrix, long len, int *fmt1, int *fmt2)
{
    long i;
    long count = 0;
    long maxcount = 0;
    MYREAL val;
    
    for(i=0;i<len; i++)
    {
        val = matrix[i];
        if(val>0.)
            count = (long)(log10(val)) + 1;
        if(count>maxcount)
            maxcount = count;
    }
    *fmt1 = 7;
    if(maxcount<2)
    {
        *fmt2 = 5;
    }
    else
    {
        *fmt2 = 2;
    }
}


///
/// print matrix line for various uses
/// - print linear shortened migration matrix in n x n matrix with - as diagonals
/// alowing for some pretty print using a format_helper() the columns are right-aligned
/// based on the width.
void pdf_print_matrix_line(long whichline, double width, long cols,long rows,MYREAL * matrix,boolean ismig)
{
    long i=0;
    long col, row = whichline;
    double offset;
    double page_width = (double) HPDF_Page_GetWidth(page);
    int fmt1=5, fmt2=3;
    long pad = ((ismig)?cols:0);
    format_helper(matrix+pad, cols * rows - pad ,&fmt1, &fmt2);
    offset = left_margin;
    if(ismig)
        i = cols;
    for(col = 0; col < cols; col++)
    {
        if(offset > page_width - 55)
        {
            offset = left_margin;
            pdf_advance(&page_height);
        }
        if(ismig && row==col)
        {
            pdf_printf_ralign(offset+width - 15, page_height, "-");
        }
        else
        {
            pdf_printf_ralign(offset + width - 5, page_height, "%*.*f", fmt1, fmt2, matrix[i]);
            i++;
        }
        offset += width;
    }
    pdf_advance(&page_height);
}

///
/// print text using a simple formatter that works on a single paramgraph
/// breaking it approx at the end of the line.
void pdf_print_comment(double lx, double *ly, char *this_text)
{
    pdf_printf(lx, *ly,'L', this_text);
    pdf_advance(ly);
}



/*
 * print header
 * ===========================================================================
 * === Titletext
 * ===========================================================================
 * === Population     Loci  Ln(L)   Theta    xNm [xNe mu] xx     xx     xx
 * xx     xx     xx xx.... -------------- ---- -------- --------
 * ----------------------------------------
 */
/// print the MLE table header
void pdf_print_result_header (double *lx, char *titletext, world_fmt * world)
{
    long p1, zz;
    double *ly = &page_height;
    double page_width;
    
    pdf_print_section_title(&page_width, ly, titletext);
    pdf_advance(&page_height);
    pdf_printf(lx[0], *ly,'L',"Population [x]");
    pdf_printf(lx[1], *ly,'L',"Loc.");
    pdf_printf(lx[2], *ly,'L',"Ln(L/L0)");
    symbol_Theta(lx[3], *ly,12,-1);
    //    pdf_printf(lx[3], *ly,'L',"Theta");
    if(world->numpop>1)
    {
        if(world->options->usem)
            pdf_printf(lx[4], *ly,'L',"M (m/mu) [+=receiving population");
        else
            pdf_printf(lx[4], *ly,'L',"xNm [+=receiving population");
    }
    pdf_advance(ly);
    pdf_printf(lx[3], *ly,'L',"[x Ne mu]");
    
    zz = 4;
    for (p1 = 0; p1 < world->numpop; p1++)
    {
        if (zz > 8)
        {
            zz = 4;
            pdf_advance(ly);
        }
        pdf_printf(lx[zz], *ly,'L',"%2li,+", p1 + 1);
        zz++;
    }
    pdf_advance(ly);
    pdf_draw_line(lx[0],*ly, page_width - 55, *ly);
    pdf_advance(ly);
}

/// print the string for a population
void pdf_print_popstring(double *lx, long pop, world_fmt *world, option_fmt *options, data_fmt *data)
{
  (void) world;
    double *ly = &page_height;
    //    char popstring[LINESIZE];
        pdf_printf(lx[0],*ly, 'L', "%2li:%10.10s",pop+1, data->popnames[options->newpops[pop]-1]);
}


/// print the replicate number
void pdf_print_replicate(double lx, world_fmt *world, long maxrep, long rep, long locus)
{
  (void) world;
    double *ly = &page_height;
    char repstring[LINESIZE];
    mysnprintf(repstring,LINESIZE, "%li", rep + 1);
    pdf_printf(lx, *ly, 'L', "%li %s", locus + 1, maxrep > 1 ? (rep == maxrep - 1 ? " A" : repstring) : "  ");
}

/* ML material needs to be excised
/// print the MLE table content for each population
void pdf_print_result_population (double *lx, long pop, world_fmt * world,
                             option_fmt * options, data_fmt * data)
{
    double *ly = &page_height;
    long skipped = 0, locus;
    long maxrep = world->options->replicate ?
    (world->options->replicatenum > 0 ?
     world->options->replicatenum + 1 : world->options->lchains + 1) : 1;
    long rep;
    pdf_print_popstring(lx, pop, world, options, data);
    for (locus = 0; locus < world->loci; locus++)
    {
        if (world->data->skiploci[locus])
        {
            skipped++;
            continue;
        }
        for (rep = 0; rep < maxrep; rep++)
        {
            pdf_print_replicate(lx[1], world, maxrep, rep, locus);
            pdf_printf(lx[2], *ly, 'L', "% 8.3f ",
                       world->atl[rep][locus].param_like);
            pdf_print_result_param (lx,  world->atl[rep][locus].param,
                                    world->numpop, pop, world->options->usem);
        }
    }
    if (world->loci - skipped > 1)
    {
        pdf_printf(lx[1], page_height, 'L', "All ");
        //locus is exactly world->loci
        // re is always one because we have only replication of single locus chains
        pdf_printf(lx[2],page_height, 'L', "% 8.3f ", world->atl[0][locus].param_like);
        pdf_print_result_param (lx,  world->atl[0][locus].param,
                                world->numpop, pop, world->options->usem);
    }
    // FPRINTF(world->outfile,"%s\n",sline);     
}


/// print the parameter for the MLE parameter printout
void
pdf_print_result_param (double *lx,  MYREAL *param, long numpop, long pop,
                        boolean usem)
{
    char    temp[LINESIZE];
    long    i;
    long    zz;
    long    msta = mstart (pop, numpop);
    long    msto = mend (pop, numpop);
    double  *ly   = &page_height;
    //int   fmtint = 8;
    //int fmtdouble = 5;
    //int digits;
    MYREAL  tmp  = 0;
    
    // population size
    if (param[pop] <= SICK_VALUE)
        pdf_printf (lx[3], *ly, 'L', "-");
    else
    {
        nice_element(param[pop], temp, 0.0001, 10, 100, 4, 2, '\0');
        pdf_printf (lx[3], *ly, 'L', "%s", temp);
        //        if (param[pop] < 0.0001 && param[pop] > 0)
        // pdf_printf (lx[3], *ly, 'L', "%3.2e ", param[pop]);
        // else
        // {
        // digits = (int) log10(param[pop]);
        // if(digits>3)
        // {
        // fmtdouble=0;
        // fmtint=digits;
        // }
        // pdf_printf (lx[3], *ly, 'L', "%*.*f ", fmtint, fmtdouble, param[pop]);
        // }
         ///
    }
    
    // migration rate
    zz=4;
    for (i = msta; i < msto; i++)
    {
        if (zz > 8)
        {
            zz = 4;
            pdf_advance(ly);
        }
        if (pop == i - msta)
        {
            pdf_printf (lx[zz], *ly, 'L', "-");
            zz++;;
        }
        if ((param[i] <= SICK_VALUE) || (param[pop] <= SICK_VALUE))
            pdf_printf (lx[zz], *ly, 'L', "-");
        else
        {
            if (usem)
            {
                //tmp = param[i];
                nice_element(param[i], temp, 0.001, 100, 1000, 3, 2, '\0');
                //if (tmp < 0.0001)
                pdf_printf (lx[zz], *ly, 'L', "%s",temp);
                //else
                //pdf_printf (lx[zz], *ly, 'L', "%7.4f ", tmp);
            }
            else
            {
                tmp = param[pop] * param[i];
                nice_element(tmp, temp, 0.0001, 10, 100, 4, 2, '\0');
                pdf_printf (lx[zz], *ly, 'L', "%s",temp);
                //		if (tmp < 0.00001)
                // pdf_printf (lx[zz], *ly, 'L', " 0.0000 ");
                // else
                // pdf_printf (lx[zz], *ly, 'L', "%7.4f ", tmp);
                 //
            }
        }
        zz++;
    }
    if (pop == numpop - 1)
        pdf_printf (lx[i-msta+4], *ly, 'L',"-");
    pdf_advance(ly);
}


void
pdf_print_results (world_fmt ** universe, option_fmt * options, data_fmt * data)
{
    double lx[]={55,140,170,220,270,320,370,420,470,520};
    
    long pop;
    double *ly = &page_height;
    //xcode    FILE *outfile;
    world_fmt *world = universe[0];
    worldoption_fmt *wopt = world->options;
    char sch[10], lch[10], cva[50];
    long rep = world->loci > 1 ? 0 : (wopt->replicate ? world->repstop : 0);
    //xcode outfile = world->outfile;
    if (options->schains == 1)
        strcpy (sch, "chain");
    else
        strcpy (sch, "chains");
    if (options->lchains == 1)
        strcpy (lch, "chain");
    else
        strcpy (lch, "chains");
    pdf_print_result_header (lx, "Maximum Likelihood estimates", world);
    for (pop = 0; pop < world->numpop; pop++)
    {
        pdf_print_result_population (lx, pop, world, options, data);
    }
    pdf_advance(ly);
    pdf_printf(lx[0],*ly,'L', "Comments:");
    pdf_advance(ly);
    pdf_printf(lx[0],*ly,'L', "The x is 1, 2, or 4 for mtDNA, haploid, or diploid data, respectively");
    pdf_advance(ly);
    pdf_printf(lx[0],*ly,'L', "There were %li short %s (%li used trees out of sampled %li)",
               options->schains, sch, options->ssteps, options->sincrement * options->ssteps);
    pdf_advance(ly);
    pdf_printf(lx[0],*ly, 'L', "and %li long %s (%li used trees out of sampled %li)\n",
               options->lchains, lch, options->lsteps,
               options->lincrement * options->lsteps);
    pdf_advance(ly);
    if (wopt->heating)
    {
        if(options->adaptiveheat!=NOTADAPTIVE)
        {
            if(options->adaptiveheat==STANDARD)
            {
                pdf_printf(lx[0],*ly,'L',
                           "Adaptive heating with %li chains was active",options->heated_chains);
            }
            else
            {
                pdf_printf(lx[0],*ly,'L',
                           "Bounded adaptive heating with %li chains was active",options->heated_chains);
            }
            pdf_advance(ly);
            pdf_printf(lx[0],*ly,'L',"check Log file (if present) for average temperatures");
            
            pdf_printf(lx[0],*ly,'L',"Average last chain temp: 1.0",
                       options->heated_chains);
            for(pop=1;pop<options->heated_chains;pop++)
                pdf_printf(lx[pop+2],*ly,'L', ", %f", universe[pop]->averageheat);
            pdf_advance(ly);
        }
        else
        {
            pdf_printf(lx[0],*ly,'L', "Static heating with %li chains was active\n",options->heated_chains);
            pdf_advance(ly);
        }
    }
    if (options->gamma)
    {
        if (world->atl[rep][world->loci].param[world->numpop2] < 10e-9)
            strcpy (cva, "0");
        else
            mysnprintf(cva,LINESIZE, "%f",
                     sqrt (1. / world->atl[rep][world->loci].param[world->numpop2]));
        pdf_printf(lx[0],*ly,'L',"With shape parameter Alpha=%g ([1/CV(mu)]^2; CV(mu)=%s)",
                   world->atl[rep][world->loci].param[world->numpop2],
                   cva);
        pdf_advance(ly);
    }
    if (world->options->replicate)
    {
        if (world->repkind == MULTIPLECHAIN)
            pdf_printf(lx[0],*ly, 'L', "COMBINATION OF ALL LONG CHAINS");
        else
            pdf_printf(lx[0],*ly, 'L', "COMBINATION OF %li MULTIPLE RUNS",
                       world->options->replicatenum);
        pdf_advance(ly);
    }
    if (world->atl[rep][world->loci].normd > LOCI_NORM)
    {
        pdf_printf(lx[0],*ly,'L',"[Last maximization needed %li cycles of maximal %i,",
                   world->atl[rep][world->loci].trials,
                   NTRIALS);
        pdf_advance(ly);
        pdf_printf(lx[0],*ly,'L',"Norm(first derivatives)=%f (Normal stopping criteria is < %f)]",
                   world->atl[rep][world->loci].normd, LOCI_NORM);
    }
    pdf_advance(ly);
    pdf_advance(ly);
    pdf_print_citation("Likelihood inference", world);
}
*/

void    pdf_print_correlation_table (world_fmt * world, option_fmt * options, data_fmt * data)
{
    const long nn = world->numpop2 + world->bayes->mu;
    const double offset = 60;
    long i;
    long j;
    double right_margin = (double) HPDF_Page_GetWidth(page) - 2.0*55.0 - offset;
    //double left_margin = 55;
    double lx=left_margin + 80;
    long frompop, topop;
    long locus;
    long loci = world->loci > 1 ? world->loci+1 : world->loci;
    /* PDF/UA (currently not called): heading and parameter labels as one
       P, the population grid as a Table like pdf_print_distance_table() */
    pretty_ua_suspend_content_same_page(page);
    pdf_advance(&page_height);
    pretty_ua_push(HPDF_UA_ROLE_P);
    pretty_ua_begin_content(page);
    pdf_printf_next(left_margin, &page_height, "Correlation tables:");
    pdf_advance(&page_height);
    for (locus=0; locus < loci; locus++)
    {
        pdf_printf (left_margin, page_height, 'L', "Locus %li",locus+1);
        for (i = 0; i < nn; i++)
        {
            if(i<world->numpop)
                symbol_Theta(left_margin, page_height, 12, i+1);
            else
                if (i==world->numpop2)
                    symbol_R(left_margin, page_height, 12, -1);
                else
                {
                    m2mm(i,world->numpop,&frompop,&topop);
                    symbol_M(left_margin, page_height, 12, frompop+1, topop+1, world->options->usem);
                }

            lx += offset;
            if(lx > right_margin)
            {
                lx = left_margin + 80;
                pdf_advance(&page_height);
            }
        }
    }
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* P */
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    for (i = 0; i < data->numpop; i++)
    {
        lx = left_margin + 80;
        pdf_advance(&page_height);
        pretty_ua_push(HPDF_UA_ROLE_TR);
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_ROW);
        pretty_ua_begin_content(page);
        pdf_printf (left_margin, page_height, 'L', "%3li %-15.15s",options->newpops[i],  data->popnames[i]);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: row header */
        for (j = 0; j < data->numpop; j++)
        {
            pretty_ua_push(HPDF_UA_ROLE_TD);
            pretty_ua_begin_content(page);
            pdf_printf(lx, page_height, 'L', " %10.4f ", data->ogeo[j][i]);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TD */
            lx += offset;
            if(lx > right_margin)
            {
                lx = left_margin + 80;
                pdf_advance(&page_height);
            }
        }
        pretty_ua_pop(); /* TR: data row */
    }
    pretty_ua_pop(); /* TABLE */
    pretty_ua_resume_content_same_page(page);
    pdf_advance(&page_height);
    pdf_advance(&page_height);
}


///
/// pretty print for tables
/// takes a lower and upper bound below and above it uses scientific notation, the range in
/// between prints fixed point notation below mid with low_mid_digits and above mid with mid_upper_digits.
long nice_element(MYREAL param, char *element, MYREAL lower, MYREAL mid, MYREAL upper,
                  int low_mid_digits, int mid_upper_digits, char delimiter)
{
    long position = 0;
    if (param < lower)
        position = mysnprintf(element,LINESIZE,"%.2e", param);
    else
    {
        if (param > upper)
            position = mysnprintf(element,LINESIZE,"%.2e", param);
        else
        {
            if(param > mid)
                position = mysnprintf(element,LINESIZE,"%.*f", mid_upper_digits,param);
            else
                position = mysnprintf(element,LINESIZE,"%.*f", low_mid_digits,param);
        }
    }
    if(delimiter != '\0')
        position += mysnprintf(element + position,LINESIZE,"%c",delimiter);
    return position;
}



void method_set(double lx, char method)
{
    switch (method)
    {
        case 'p':
            pdf_printf(lx, page_height, 'L', "Parameters are evaluated at percentiles using bisection method (slow, but exact).");
            break;
        case 's':
            pdf_printf(lx, page_height, 'L',"Parameters are evaluated at percentiles");
            pdf_advance(&page_height);
            pdf_printf(lx, page_height, 'L',"using cubic splines of profiled parameter (faster, but not so exact).");
            break;
        case 'd':
            pdf_printf(lx, page_height, 'L',"Parameters are evaluated at pre-defined values\n");
            break;
        case 'q':
            pdf_printf(lx, page_height, 'L', "Parameters are evaluated assuming complete independence\n");
            break;
        case 'f':
            pdf_printf(lx, page_height, 'L', "Parameters are evaluated assuming complete independence");
            pdf_advance(&page_height);
            pdf_printf(lx, page_height, 'L',"and then once maximized at the found profiled parameter value");
            break;
    }
    pdf_advance(&page_height);
}

void pdf_table_footnote(double lx, long failed, boolean percentiles)
{
    char * foot1 = "If the percentile column is marked with **** then the convergence to the percentile value failed";
    char * foot2 = "The values are still CORRECT but not at the percentile of the profile parameter";
    char * foot3 = "Values with a * are NOT at the percentiles!";
    char * foot4 = "The convergence to the percentile value FAILED.";
    if(failed>0)
    {
        pdf_printf(lx, page_height, 'L', percentiles ? foot3 : foot1);
        pdf_advance(&page_height);
        pdf_printf(lx, page_height, 'L', percentiles ? foot4 : foot2);
        pdf_advance(&page_height);
    }
}

///
/// translate buffer table (syntax similar to LaTeX) into table header and table elements
void  translate_buffer_table(long cols, long rows, char **thebuffer, char **header, char ***elements)
{
    char *temp;
    char *buffer;
    char *savebuffer;
    long z = 0;
    long r = 0;
    //  long position=0;
    
    buffer = (char *) mycalloc(strlen(*thebuffer)+1,sizeof(char));
    savebuffer= buffer;
    strcpy(buffer,*thebuffer);
    while((temp=strsep(&buffer,"&"))!=NULL && buffer!=NULL )
    {
        if(temp[0]=='%')
            break;
        else
        {
            mysnprintf(header[z++],LINESIZE,"%s",temp);
        }
    }
    z=0;
    r=0;
    while((temp=strsep(&buffer,"&"))!=NULL && buffer!=NULL)
    {
        if(r==rows-1 && z>=cols)
        {
            //	  position = (long) strlen(strstr(thebuffer,buffer))+1;
            // memcpy(*thebuffer,buffer,(strlen(buffer)+1)*sizeof(char));
            break;
        }
        if(temp[0]=='%')
            break;
        if(temp[0]=='@')
        {
            z=0;
            r++;
        }
        else
        {
            if(z<cols)
            {
                mysnprintf(elements[r][z],LINESIZE,"%s",temp);
                z++;
            }
            else
            {
                if(r<rows)
                    warning("column counter exceeded available columns: z=%li temp=%s\n",z, temp);
                else
                    break;
            }
        }
    }
    myfree(savebuffer);
    //  return position;
}
///
/// extract column out of  buffer table (syntax similar to LaTeX) into table header and table elements
void  extract_column_buffer_table(long col, long cols, long rows, char **thebuffer, double *x)
{
    char *temp;
    char *buffer;
    char *savebuffer;
    long z = 0;
    long r = 0;
    //  long position=0;
    
    buffer = (char *) mycalloc(strlen(*thebuffer)+1,sizeof(char));
    savebuffer= buffer;
    strcpy(buffer,*thebuffer);
    while((temp=strsep(&buffer,"&"))!=NULL && buffer!=NULL )
    {
        if(temp[0]=='%')
            break;
        else
        {
            z++;
            //            mysnprintf(header[z++],LINESIZE,"%s",temp);
        }
    }
    z=0;
    r=0;
    while((temp=strsep(&buffer,"&"))!=NULL && buffer!=NULL)
    {
        if(r==rows-1 && z>=cols)
        {
            //	  position = (long) strlen(strstr(thebuffer,buffer))+1;
            // memcpy(*thebuffer,buffer,(strlen(buffer)+1)*sizeof(char));
            break;
        }
        if(temp[0]=='%')
            break;
        if(temp[0]=='@')
        {
            z=0;
            r++;
        }
        else
        {
            if(z==col)
	      x[r] = (double) atof(temp);
            
            if(z<cols)
            {
                //mysnprintf(elements[r][z],LINESIZE,"%s",temp);
                z++;
            }
            else
            {
                if(r<rows)
                    warning("column counter exceeded available columns: z=%li temp=%s\n",z, temp);
                else
                    break;
            }
        }
    }
    myfree(savebuffer);
    //  return position;
}


// generic table generator package
// containing functions:
// pdf_table()
// find_col_width()
// define_col_start()
// pdf_print_table_header()

///
/// finds the width of all columns given the elements of the table
void  find_col_width(int cols, int rows, char ***elements, char **header, double *col_widths)
{
    double w;
    double keepw;
    int row;
    int col;
    
    for(col=0;col < cols; col++)
    {
        keepw = (double) HPDF_Page_TextWidth(page, header[col]);
        for(row=0;row < rows; row++)
        {
            w = (double) HPDF_Page_TextWidth(page, elements[row][col]);
            if(w > keepw)
                keepw = w;
        }
        col_widths[col] = keepw;
    }
}

///
/// align column
double align_column(char position, double cw, double col_leftmargin)
{
    double loc = 0.;
    switch(position)
    {
        case 'R':
            loc = col_leftmargin + cw;
            break;
        case 'C':
            loc = col_leftmargin + cw/2.0;
            break;
        case 'L':
        default:
            loc = col_leftmargin;
            break;
    }
    return loc;
}

///
/// sets X-coordinates to start the columns
void  define_col_start(double cols, double * col_widths, int col_overflow, char *position, double page_width, double separator, double *col_starts)
{
    int col;
    char pos;
    if(position==NULL)
        pos='L';
    else
        pos=position[0];
    col_starts[0] = align_column(pos, col_widths[0], left_margin);
    for(col=1; col < cols; col++)
    {
        if(position==NULL)
            pos='L';
        else
            pos=position[col];
        col_starts[col] =  align_column(pos, col_widths[col], separator + col_starts[col-1] + col_widths[col-1]);
        if((col_starts[col] + col_widths[col]) > page_width) //correct for 'L', but questionable for 'R'
        {
            if(col_overflow==0)
                col_starts[col] = col_starts[0];
            else
            {
                if(col_overflow <= col)
                    col_starts[col] = col_starts[col_overflow];
                else
                    col_starts[col] = col_starts[0];
            }
            //	  fprintf(stdout,">>> %f %f %f\n",col_starts[col],col_widths[col], separator);
        }
    }
}

///
/// prints the table header at column positions
///
/// if symbolstring is drawn entirely in the symb font by pdf_print_symbol()
/// ("Theta_%i"/"Q_%i"), fill out with its Unicode text and return TRUE so
/// the caller can open the cell's content with an /ActualText
static boolean pdf_print_symbol_actual_text(char *symbolstring, char *out, size_t outsize)
{
    int topop;
    if (symbolstring == NULL)
        return FALSE;
    if (symbolstring[0] == 'T' && symbolstring[1] == 'h' &&
        sscanf(symbolstring, "Theta_%i", &topop) == 1)
    {
        mysnprintf(out, outsize, "\xce\x98%i", topop);
        return TRUE;
    }
    if (symbolstring[0] == 'Q' && symbolstring[1] == '_' &&
        sscanf(symbolstring, "Q_%i", &topop) == 1)
    {
        mysnprintf(out, outsize, "\xce\x98%i", topop);
        return TRUE;
    }
    return FALSE;
}

void  pdf_print_table_header(char * position, int cols, double *col_starts,char **header)
{
    int col;
    char pos;
    long oldcolstarts = -1;
    char actual[STRSIZE];
    if (ua_repeat_header)
    {
        pretty_ua_begin_artifact(page);
        for(col=0; col < cols; col++)
        {
            pos = position==NULL ? 'L' : position[col];
            if(col_starts[col] < oldcolstarts)
                pdf_advance(&page_height);
            pdf_print_symbol(col_starts[col], 10, pos, header[col]);
            oldcolstarts = (long) col_starts[col];
        }
        pretty_ua_end_artifact(page);
        return;
    }
    /* one TR for the header row */
    pretty_ua_push(HPDF_UA_ROLE_TR);
    for(col=0; col < cols; col++)
    {
        if(position==NULL)
            pos='L';
        else
            pos=position[col];
        if(col_starts[col] < oldcolstarts)
        {
            pdf_advance(&page_height);
        }
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        if (pdf_print_symbol_actual_text(header[col], actual, sizeof(actual)))
            pretty_ua_begin_content_with_actual_text(page, actual);
        else
            pretty_ua_begin_content(page);
        pdf_print_symbol(col_starts[col], 10, pos, header[col]);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH */
        oldcolstarts = (long) col_starts[col];
    }
    pretty_ua_pop(); /* TR: header row */
}

void pdf_print_symbol_no(char value, char* symbolstring, double lx, char pos)
{
  (void) value;
    //if (value!='?')
    pdf_printf(lx, page_height, pos, "%s", symbolstring);
    //    else
    //pdf_printf(lx, *page_height, pos, "%s", "?");
}


void pdf_print_symbol(double lx, int fontsize, char pos, char *symbolstring)
{
    int topop;
    int frompop;
    char value = '?';
    if (symbolstring != NULL)
    {
        value = symbolstring[0];
    }
    switch(value)
    {
        case 'T':
            if(symbolstring[1]=='h')
            {
                sscanf(symbolstring,"Theta_%i",&topop);
                symbol_Theta(lx, page_height, fontsize, topop);
            }
            else
                pdf_print_symbol_no(value, symbolstring, lx, pos);
            break;
        case 'Q':
            if(symbolstring[1]=='_')
            {
                sscanf(symbolstring,"Q_%i",&topop);
                symbol_Theta(lx, page_height, fontsize, topop);
            }
            else
                pdf_print_symbol_no(value, symbolstring, lx,pos);
            break;
        case 'M':
            if(symbolstring[1]!='_')
                pdf_printf(lx, page_height, pos, "%s", symbolstring);
            else
            {
                sscanf(symbolstring,"M_%i->%i",&frompop,&topop);
                symbol_M(lx, page_height, fontsize, frompop, topop, TRUE);
            }
            break;
        case 'x':
            if(symbolstring[1]=='N')
            {
                sscanf(symbolstring,"xNm_%i->%i",&frompop,&topop);
                symbol_M(lx, page_height, fontsize, frompop, topop, TRUE);
            }
            else
                pdf_print_symbol_no(value, symbolstring, lx, pos);
            break;
        case '_':
            switch (symbolstring[1])
        {
            case 'T':
                pdf_printf(lx, page_height, pos, "%s", symbolstring+1);//should print TOTAL
                break;
            case 'H':
                symbol_Hexp(lx, page_height, fontsize);
                break;
        }
            break;
        default:
            pdf_print_symbol_no(value, symbolstring, lx,pos);
    }
}

//
// generic table generator using header and elements arrays
// \param double left_margin left edge of table
// \param double * page_height page height
// \param int cols number of columns in table if there are too many columns then new line
// \param int rows number of rows in table, if a new page is needed then header is repeated
// \param char *** elements all table elements, currently no formatting of these
// \param char ** header   header row
// \param char ** header2  second header row NULL of not needed
// \param char *position position of all elements: L=left, R=right, C=center
// \param int col_overflow when there are too many columns this is the column to restart
long pdf_table2(int cols, int rows, char **header, char **header2, char ***elements, char *position, int col_overflow, double separator)
{
    boolean new_page=FALSE;
    
    int row;
    int col;
    long location=0;
    
    char pos;
    char actual[STRSIZE];
    
    double *col_widths;
    double page_width = (double) HPDF_Page_GetWidth(page);
    double right_margin = page_width - 55;
    double *col_starts;
    double oldcol = DBL_MAX - 1.0;
    
    col_widths = (double *) mycalloc(cols,sizeof(double));
    col_starts = (double *) mycalloc(cols,sizeof(double));
    
    find_col_width(cols, rows, elements, header, col_widths);
    define_col_start(cols, col_widths, col_overflow, position, right_margin, separator, col_starts);
    
    /* keep the header with at least the first row: start a new page when
       less than three lines are left */
    if (page_height - 3 * LINESTRETCH < 55.)
        pdf_page_advance_or_not(&page_height, page_height + 1.0);
    pretty_ua_push(HPDF_UA_ROLE_TABLE);
    pdf_print_table_header(position, cols, col_starts,header);
    if (header2!=NULL)
    {
        pdf_advance(&page_height);
        pdf_print_table_header(position, cols, col_starts,header2);
    }
    new_page = pdf_advance(&page_height);
    pretty_ua_begin_artifact(page);
    pdf_draw_line(55,page_height+5.0,right_margin, page_height+5.0);
    pretty_ua_end_artifact(page);
    
    for(row=0; row< rows; row++)
    {
        if(new_page)
        {
	  ua_repeat_header = TRUE;
	  pdf_print_table_header(position, cols,col_starts,header);
            if (header2!=NULL)
            {
                pdf_advance(&page_height);
                pdf_print_table_header(position, cols, col_starts,header2);
            }
	  ua_repeat_header = FALSE;
            pdf_advance(&page_height);
            pretty_ua_begin_artifact(page);
            pdf_draw_line(55.,page_height,right_margin, page_height);
            pretty_ua_end_artifact(page);
            new_page = pdf_advance(&page_height);
        }
        /* the column-0 line/page check of the column loop, run before
           this row's TR exists so a header repeat never leaves an empty TR */
        if(col_starts[0] < oldcol)
        {
            new_page = pdf_advance(&page_height);
            if(new_page)
            {
                ua_repeat_header = TRUE;
                pdf_print_table_header(position, cols,col_starts,header);
                if (header2!=NULL)
                {
                    pdf_advance(&page_height);
                    pdf_print_table_header(position, cols, col_starts,header2);
                }
                ua_repeat_header = FALSE;
                pdf_advance(&page_height);
                pretty_ua_begin_artifact(page);
                pdf_draw_line(55.,page_height,right_margin, page_height);
                pretty_ua_end_artifact(page);
                new_page = pdf_advance(&page_height);
            }
        }
        pretty_ua_push(HPDF_UA_ROLE_TR);
        for(col=0;col < cols; col++)
        {
            if(col > 0 && col_starts[col] < oldcol)
            {
                new_page = pdf_advance(&page_height);
                if(new_page)
                {
                    /* page break mid-row: continue the row as a new TR
                       after the repeated header */
                    pretty_ua_pop(); /* TR: first part of this row */
                    ua_repeat_header = TRUE;
                    pdf_print_table_header(position, cols,col_starts,header);
                    if (header2!=NULL)
                    {
                        pdf_advance(&page_height);
                        pdf_print_table_header(position, cols, col_starts,header2);
                    }
                    ua_repeat_header = FALSE;
                    pdf_advance(&page_height);
                    pretty_ua_begin_artifact(page);
                    pdf_draw_line(55.,page_height,right_margin, page_height);
                    pretty_ua_end_artifact(page);
                    new_page = pdf_advance(&page_height);
                    pretty_ua_push(HPDF_UA_ROLE_TR);
                }
            }
            if(position==NULL)
                pos='L';
            else
                pos=position[col];
            pretty_ua_push(HPDF_UA_ROLE_TD);
            if (pdf_print_symbol_actual_text(elements[row][col], actual, sizeof(actual)))
                pretty_ua_begin_content_with_actual_text(page, actual);
            else
                pretty_ua_begin_content(page);
            pdf_print_symbol(col_starts[col],10,pos,elements[row][col]);
            //            pdf_printf(col_starts[col],*page_height, pos, "%s",elements[row][col]);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TD */
            oldcol = col_starts[col];
        }
        pretty_ua_pop(); /* TR */
    }
    pdf_advance(&page_height);
    pretty_ua_pop(); /* TABLE */
    myfree(col_widths);
    myfree(col_starts);
    return location;
}

//
// generic table generator using a buffer that contains header and elements, these
// are then split into header and elements, this approach allows to use the existing
// machinery for MPI.
// \param double left_margin left edge of table
// \param double * page_height page height
// \param int cols number of columns in table if there are too many columns then new line
// \param int rows number of rows in table, if a new page is needed then header is repeated
// \param char *** elements all table elements, currently no formatting of these
// \param char ** header   header row
// \param char *position position of all elements: L=left, R=right, C=center
// \param int col_overflow when there are too many columns this is the column to restart
void pdf_table(int cols, int rows, char **buffer, char *position, int col_overflow, double separator)
{
    int row;
    //  long location=0;
    char **header;
    char ***elements;
    
    charvec2d(&header, cols, LINESIZE);
    elements = (char ***) mycalloc(rows, sizeof(char **));
    for(row=0; row < rows; row++)
    {
        charvec2d(&(elements[row]),cols, LINESIZE);
    }
    
    translate_buffer_table(cols, rows, buffer, header, elements);
    
    pdf_table2(cols, rows, header, NULL, elements, position, col_overflow, separator);
    
    free_charvec2d(header);
    for(row=0; row < rows; row++)
        free_charvec2d(elements[row]);
    myfree(elements);
    // return location;
}




///
/// plot event histograms
void
pdf_event_histogram(long loci, long numparams,  world_fmt *world)
{
    double   page_width;
    double   lx;
    double   ly;
    double   ph;
    double   delta;
    double   w;
    double * binning;
    
    long    eventbinnum_allmax = 0L;
    long    loc;
    long    i;
    long    i0;
    long    j;
    long    bins;
    long    frompop;
    long    topop;
    long  * eventbinnum;
    
    char  * set50;
    char  * set95;
    char    title[LINESIZE];
    //double total;
    
    double ** eventbins_all;
    
    duo ** eventbins;
    HPDF_UA_StructElem figure_elem;
    
    
    if (loci > 1)
        mysnprintf(title,LINESIZE,"Summary of events through time over all loci");
    else
        mysnprintf(title,LINESIZE,"Events through time");
    
    // add a new page so that we can print at least four histograms
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    
    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0, 0, 0);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    // first histogram position
    page_height -= 150;
    lx = 100;
    ly = page_height;
    
    //    for (loc = 0; loc < loci; loc++)
    //  {
    loc = loci > 1 ? loci : 0;
    eventbinnum = world->mighistloci[loc].migeventbinnum;
    for(i0=0; i0< numparams; i0++)
    {
      if(shortcut(i0,world,&i))
	{
	  continue;
	}
      
        if(eventbinnum[i] > eventbinnum_allmax)
            eventbinnum_allmax = eventbinnum[i];
    }

    doublevec2d(&eventbins_all,numparams,eventbinnum_allmax);
    //total = 0.0;
    for (loc = 0; loc < loci; loc++)
    {
        eventbinnum = world->mighistloci[loc].migeventbinnum;
        eventbins = world->mighistloci[loc].migeventbins;
        for(i0=0; i0< numparams; i0++)
        {
	  if(shortcut(i0,world,&i))
	    {
	      continue;
	    }
	  for(j=0; j < eventbinnum[i]; j++)
	    {
	      if(eventbins[i][j][0] > 0.0f)
		{
		  eventbins_all[i][j] += (double) eventbins[i][j][0];
		  //total += (MYREAL) eventbins[i][j][0];
		}
	    }
        }
    }
    bins = eventbinnum_allmax;
    
    set50 = (char *) mycalloc(bins+1, sizeof(char));
    set95 = (char *) mycalloc(bins+1, sizeof(char));
    memset (set50, '0', (size_t) bins * sizeof(char));
    memset (set95, '0', (size_t) bins * sizeof(char));
    
    binning = (double *) mycalloc (bins+1, sizeof (double));
    
    delta = (double) world->mighistloci[0].eventbinsize;
    binning[0] = 0.5 * delta;
    for (i = 1; i < bins; i++)
        binning[i] = delta + binning[i - 1];
    
    for (i0 = (world->options->mighist_all ? 0 : world->numpop); i0 < numparams; i0++)
    {
        if(shortcut(i0,world,&i))
	{
	  continue;
	}
	if(i<world->numpop2)
	  m2mm(i, world->numpop, &frompop, &topop);
	else
	  {
	    if (i0==world->numpop2 && world->bayes->mu)
	      {
		warning("histogram of expected rate changes not implemented");
		continue;
	      }
	    else if (i0 >= world->numparamcumvec[SPLITSTDPRIOR] && i0 < world->numparamcumvec[MLFPRIOR])
	      continue; // growth rates and ML alpha have no events
	    else
	      d2mm(i, world, &frompop, &topop);
	  }
        figure_elem = pretty_ua_push(HPDF_UA_ROLE_FIGURE);
        pretty_ua_set_alt_text("Histogram of the timing of coalescent/migration "
                "events for one model parameter (see the adjacent symbol for "
                "which one), summed over the sampled genealogies.");
        pretty_ua_begin_content(page);
        (void) figure_elem;
        if(frompop==topop)
        {
            pdf_print_contents_at(lx-30,ly+125,"Freq. for ");
            symbol_Theta(lx+12, ly+125,12,frompop+1);
        }
        else
        {
            pdf_print_contents_at(lx-30,ly+125,"Freq. for ");
	    if (i0<world->numpop2)
	      symbol_M(lx+12, ly+125, 12, frompop+1, topop+1, world->options->usem);
	    else
	      {
		if (i0==world->numpop2 && world->bayes->mu)
		  symbol_R(lx+12, ly+125, 12,-1);
		else
		  symbol_D(lx+12, ly+125, 12, frompop+1, topop+1);
	      }
        }
        pdf_print_contents_at(lx+90,ly-25, "Time [expected mutations; generations = time / mutation rate per generation]");
        HPDF_Page_SetFontAndSize (page, helv, 10.0);
        pdf_histogram(eventbins_all[i], set50, set95, bins, delta,
                      0., -999, lx, ly, page_width - 55 - lx, 116,TRUE,NULL);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* FIGURE */
        page_height -= 160;
        if(i < (numparams-1))
	  {
            pdf_page_advance_or_not(&page_height, 50);
            ph = (double) HPDF_Page_GetHeight(page) - 55.0 - LINESTRETCH;
            if(page_height >= ph)
	      page_height -= 150;
            ly = page_height;
	  }
    }
    myfree(binning);
    myfree(set50);
    myfree(set95);
    free_doublevec2d(eventbins_all);
}


///
/// skyline=PARAM: table of the segment multipliers (same tagging as
/// pdf_bayes_print_ess(): H2 title, Table with a TH header row and one TR
/// of TD cells per row; rows are closed before pdf_advance() so that a page
/// break never splits an open row)
void pdf_skyline_param_table(world_fmt *world)
{
  static const char *heads[9] = {"Parameter", "Seg.", "From", "Locus",
                                 "2.5%", "Multiplier", "97.5%", "Value", "ESS"};
  static const double xs[9] = {55, 170, 205, 265, 305, 355, 420, 470, 540};
  skyline_row_fmt *rows;
  double trials, accept, w, page_width;
  long n, i, c;
  char title[LINESIZE], cell[9][64];
  if (world->sky_nent == 0 && world->sky_ng == 0)
    return;
  n = skyline_param_summary(world, &rows, &trials, &accept);
  left_margin = 55;
  mysnprintf(title, LINESIZE, "Parametric skyline: multipliers of Theta and M");
  pdf_new_page("");
  HPDF_Page_SetFontAndSize(page, helvob, 16.0);
  w = (double) HPDF_Page_TextWidth(page, title);
  page_height = (double) HPDF_Page_GetHeight(page);
  page_width = (double) HPDF_Page_GetWidth(page);
  pretty_ua_push(HPDF_UA_ROLE_H2);
  pretty_ua_begin_content(page);
  pdf_print_contents_at((page_width - w) / 2, page_height - 100, title);
  pretty_ua_end_content(page);
  pretty_ua_pop(); /* H2 */
  HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
  page_height -= 126;
  pretty_ua_begin_artifact(page);
  pdf_draw_line(50, page_height, page_width - 50, page_height);
  pretty_ua_end_artifact(page);
  HPDF_Page_SetFontAndSize(page, helv, 10.0);
  pdf_advance(&page_height);
  pretty_ua_push(HPDF_UA_ROLE_P);
  pretty_ua_begin_content(page);
  pdf_print_contents_at(left_margin, page_height,
                        "Segment 1 (today) is the reference; Value = parameter x multiplier (median); All = loci combined.");
  pretty_ua_end_content(page);
  pretty_ua_pop(); /* P */
  if (world->sky_ng > 0)
    {
      pdf_advance(&page_height);
      pretty_ua_push(HPDF_UA_ROLE_P);
      pretty_ua_begin_content(page);
      pdf_print_contents_at(left_margin, page_height,
                            "Theta (growth): multiplier exp(-g t) at the segment start t, from the joint posterior of Theta and g.");
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* P */
    }
  pdf_advance(&page_height);
  pdf_advance(&page_height);
  pretty_ua_push(HPDF_UA_ROLE_TABLE);
  pretty_ua_push(HPDF_UA_ROLE_TR);
  for (c = 0; c < 9; c++)
    {
      pretty_ua_push(HPDF_UA_ROLE_TH);
      pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
      pretty_ua_begin_content(page);
      pdf_print_contents_at(xs[c], page_height, (char *) heads[c]);
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* TH */
    }
  pretty_ua_pop(); /* TR: header */
  pdf_advance(&page_height);
  pretty_ua_begin_artifact(page);
  pdf_draw_line(50, page_height, page_width - 50, page_height);
  pretty_ua_end_artifact(page);
  pdf_advance(&page_height);
  for (i = 0; i < n; i++)
    {
      skyline_row_fmt *r = &rows[i];
      mysnprintf(cell[0], 64, "%s", r->label);
      mysnprintf(cell[1], 64, "%li", r->seg + 1);
      mysnprintf(cell[2], 64, "%.4f", r->t0);
      if (r->locus < 0) mysnprintf(cell[3], 64, "All"); else mysnprintf(cell[3], 64, "%li", r->locus + 1);
      mysnprintf(cell[4], 64, "%.3f", r->q025);
      mysnprintf(cell[5], 64, "%.3f", r->q50);
      mysnprintf(cell[6], 64, "%.3f", r->q975);
      if (r->v50 < 0.0) mysnprintf(cell[7], 64, "-"); else mysnprintf(cell[7], 64, "%.4g", r->v50);
      if (r->ess < 0.0) mysnprintf(cell[8], 64, "-"); else mysnprintf(cell[8], 64, "%.0f", r->ess);
      pretty_ua_push(HPDF_UA_ROLE_TR);
      for (c = 0; c < 9; c++)
        {
          pretty_ua_push(HPDF_UA_ROLE_TD);
          pretty_ua_begin_content(page);
          pdf_print_contents_at(xs[c], page_height, cell[c]);
          pretty_ua_end_content(page);
          pretty_ua_pop(); /* TD */
        }
      pretty_ua_pop(); /* TR */
      pdf_advance(&page_height);
    }
  pretty_ua_pop(); /* Table */
  if (trials > 0.0)
    {
      char line[LINESIZE];
      pdf_advance(&page_height);
      mysnprintf(line, LINESIZE, "Acceptance ratio of the multiplier moves: %.0f/%.0f = %.5f", accept, trials, accept / trials);
      pretty_ua_push(HPDF_UA_ROLE_P);
      pretty_ua_begin_content(page);
      pdf_print_contents_at(left_margin, page_height, line);
      pretty_ua_end_content(page);
      pretty_ua_pop(); /* P */
      pdf_advance(&page_height);
    }
  myfree(rows);
}

///
/// plot skyline histograms
void
pdf_skyline_histogram(long loci, long numparams,  world_fmt *world, boolean enlarged)
{
  boolean   mu = world->bayes->mu;
    double   page_width;
    double   lx;
    double   ly;
    double   ph;
    double   delta;
    double   w;
    double * binning;
    double **confidence;
    double   c;
    double   lasttimebin;
    double   upperlimit;
    double maxtime;
    MYREAL *eventbin1max;
    //    double  confidencesum;
    long    clong;
    long    eventbinnum_allmax = 0L;
    long    loc;
    long    i;
    long    i0;
    long    j;
    long    bins;
    long    adjustbins;
    long    pop;
    long    frompop;
    long    topop;
    long  * eventbinnum;
    long    np2   = world->numpop2;
    long    nspec = world->species_model_size;
    long    npall = np2 + world->bayes->mu + nspec * 2;

    char  * set50;
    char  * set95;
    char    title[LINESIZE];
    
    
    double ** eventbins_all;
    MYREAL **std;
    
    tetra ** eventbins;
    species_fmt *s;
    
    if (loci > 1)
    {
        mysnprintf(title,LINESIZE,"Summary of parameter values through %s over all loci",
                enlarged ? "RECENT time" : "time");
    }
    else
    {
        mysnprintf(title,LINESIZE,"Parameter values through %s",enlarged ? "RECENT time" : "time");
    }
    // add a new page so that we can print at least four histograms
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    
    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0, 0, 0);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    // first histogram position
    page_height -= 150;
    lx = 100;
    ly = page_height;
    
    //    for (loc = 0; loc < loci; loc++)
    // {
    loc = (loci > 1) ? loci : 0;
    eventbinnum = world->mighistloci[loc].eventbinnum;
    for(i0=0; i0< npall; i0++)
    {
        if(shortcut(i0,world,&i))
	{
	  continue;
	}
      
        if(eventbinnum[i] > eventbinnum_allmax)
            eventbinnum_allmax = eventbinnum[i];
    }
    // }
    doublevec2d(&eventbins_all,npall, eventbinnum_allmax+1);
    doublevec2d(&std,npall, eventbinnum_allmax+1);
    doublevec2d(&confidence,npall, eventbinnum_allmax+1);
    eventbin1max = (MYREAL *) mycalloc(npall,sizeof(MYREAL));
    loc = (loci > 1) ? loci : 0;
    eventbinnum = world->mighistloci[loc].eventbinnum;
    eventbins = world->mighistloci[loc].eventbins;
    for(i0=0; i0< numparams; i0++)
    {
        if(shortcut(i0,world,&i))
	{
	  continue;
	}    
        for(j=0; j < eventbinnum[i]; j++)
        {
            if(eventbins[i][j][1] > 0.0f)
            {
	      eventbins_all[i][j] = (double) eventbins[i][j][0];
	      std[i][j] = (MYREAL) eventbins[i][j][2] * 1.96; // standard error * 1.96
	      //old e...[2] changed to stderr: std[i][j] = (MYREAL) eventbins[i][j][2]; // standard deviation
	      if((double) eventbins[i][j][1] > eventbin1max[i])
		eventbin1max[i] = (double) eventbins[i][j][1];
            }
        }
    }
    
    for(i0=0; i0< numparams; i0++)
      {
	if(shortcut(i0,world,&i))
	  {
	    continue;
	  }    
        for(j=0; j < eventbinnum[i]; j++)
        {
            //c = MAX(0.0,MIN(1.0,(double) (eventbins[i][j][1])));
            clong = (long) eventbins[i][j][4];
            if(clong < 100 )
                c = 0.01;
            else if(clong < 400)
                c = 0.1;
            else if (clong < 1600)
                c = 0.5;
            else if (clong < 3200)
                c = 0.70;
            else if (clong < 6400)
                c = 0.8;
            else if (clong < 12800)
                c = 0.9;
            else
                c = 1.0;
            
            confidence[i][j] = 1.0 - c;
        }
    }
    
    bins = eventbinnum_allmax;
    
    set50 = (char *) mycalloc(bins+1, sizeof(char));
    set95 = (char *) mycalloc(bins+1, sizeof(char));
    memset (set50, '0', (size_t) bins * sizeof(char));
    memset (set95, '0', (size_t) bins * sizeof(char));
    
    binning = (double *) mycalloc (bins+1, sizeof (double));
    
    delta = (double) world->mighistloci[0].eventbinsize;
    binning[0] = 0.5 * delta;
    for (i = 1; i < bins; i++)
        binning[i] = delta + binning[i - 1];
    
    for (i0 = (world->options->mighist_all ? 0 : world->numpop); i0 < numparams; i0++)
    {
      frompop = -1;
      topop = -1;
      
      if(shortcut(i0,world,&i))
	{
	  continue;
	}

	/* one Figure per parameter, closed before every later continue */
	pretty_ua_push(HPDF_UA_ROLE_FIGURE);
	pretty_ua_set_alt_text("Plot of one model parameter's estimated value "
		"through time (see the adjacent symbol for which parameter), "
		"with a shaded confidence band.");
	pretty_ua_begin_content(page);
	if(i<world->numpop2)    
	  {
	    m2mm(i, world->numpop, &frompop, &topop);
	    if(frompop==topop)
	      {
		symbol_Theta(lx-40, ly+125, 12, frompop+1);
	      }
	    else
	      {
		symbol_M(lx-40, ly+125, 12, frompop+1, topop+1, world->options->usem);
	      }
	  }
	else
	  {
	    if (i0==world->numpop2 && mu)
	      {
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* FIGURE */
		continue;
	      }
	    else
	      {
		s = get_which_species_model(i,world->species_model,world->species_model_size);
		/* Both divergence parameters of a species pair must set topop: it
		   is the population whose tip dates are drawn along the x axis
		   further down. The spread parameter (paramindex_sigma) used to
		   fall through with topop still -1, and the tip-date loop then
		   indexed numind[-1] and crashed -- any divergence model with a
		   datefile and a skyline plot. get_which_species_model() returns
		   NULL for anything that is neither, so the NULL check is not
		   decoration. */
		if (s != NULL)
		  {
		    frompop = s->from;
		    topop   = s->to;
		    if (i==s->paramindex_mu)
		      symbol_D(lx-40, ly+125, 12, frompop+1, topop+1);
		    else
		      symbol_S(lx-40, ly+125, 12, frompop+1, topop+1);
		  }
	      }
	  }
	pdf_print_contents_at(lx+90,ly-25, "Time [expected mutations; generations = time / mutation rate per generation]");
        HPDF_Page_SetFontAndSize (page, helv, 10.0);
        
        // focus on all recorded times or only on 0..mean of largest population
        if(!enlarged)
        {
            // all records
            upperlimit = quantiler(eventbins_all[i], 1.00, 1.00, (long) bins/2,bins);
            if(upperlimit < ((double) (2*world->bayes->histogram[loc].modes[i])))
	      upperlimit =  (double) (2*world->bayes->histogram[loc].modes[i]);
            pdf_histogram_plus(eventbins_all[i], std[i], set50, set95, bins, delta,
                               0., -9999, lx, ly, page_width - 55 - lx, 116, upperlimit, TRUE, world, confidence[i], topop);
        }
        else
        {
            // up to mean of largest population
            loc = (loci > 1) ? loci : 0;
            //            m2mm(i, world->numpop, &frompop, &topop);
            maxtime = (double) world->bayes->histogram[loc].means[0];
            for(pop=1;pop<world->numpop;pop++)
            {
                if(world->bayes->histogram[loc].means[pop]>maxtime)
		  maxtime= (double) world->bayes->histogram[loc].means[pop];
            }
            //xcode j=eventbinnum[i]-1;
            adjustbins = (long) (ceil(maxtime/delta));
            // why could bin be smaller than adjustbins?
            bins = bins < adjustbins ? bins : adjustbins;
            if(bins==0)
              {
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* FIGURE */
                continue;
              }
            lasttimebin = delta * bins;
            // evaluates how much of the y-axis should be shown
            upperlimit = quantiler(eventbins_all[i], 1.0, 0.95, (long) bins/2,bins);
            pdf_histogram_plus(eventbins_all[i], std[i], set50, set95, bins, delta,
                               0., lasttimebin,
                               lx, ly, page_width - 55 - lx, 116, upperlimit ,TRUE, world, confidence[i], topop);
        }
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* FIGURE */
        page_height -= 160;
        if(i < (numparams-1))
        {
            pdf_page_advance_or_not(&page_height, 50);
            ph = (double) HPDF_Page_GetHeight(page) - 55.0 - LINESTRETCH;
            if(page_height >= ph)
                page_height -= 150;
            ly = page_height;
        }
    }
    myfree(binning);
    myfree(set50);
    myfree(set95);
    free_doublevec2d(eventbins_all);
    free_doublevec2d(std);
    free_doublevec2d(confidence);
    myfree(eventbin1max);
}
///
/// Data set was subsampled and used a random sample of size
void pdf_print_random_subset(data_fmt * data, option_fmt *options)
{
    long locus;
    long pop;
    char *name;
    char **header;
    char ***elements;
    double page_width;
    long elements_alloc = data->loci * data->numpop;
    long linenumber;
    long maxnum;
    long count = 0;
    long ind;
    long index;
    long length;
    if(options->randomsubset > 0)
    {
        //print title
      page_width = (double) HPDF_Page_GetWidth(page);
        pdf_print_section_title(&page_width, &page_height, "Subsampled dataset");
        pdf_advance(&page_height);
        pretty_ua_push(HPDF_UA_ROLE_P);
        pretty_ua_begin_content(page);
        pdf_printf(55.,page_height, 'L', "Data set was subsampled randomly per population: %li samples taken",
                   options->randomsubset);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* P */
        pdf_advance(&page_height);
        charvec2d(&header, 3,LINESIZE);
        mysnprintf(header[0],LINESIZE,"Locus");
        mysnprintf(header[1],LINESIZE,"Population");
        mysnprintf(header[2],LINESIZE,"Individuals");
        name = (char*) mycalloc(options->nmlength+1,sizeof(char));
        elements = (char ***) mycalloc(elements_alloc, sizeof(char**));
        linenumber=0;
        for (locus=0; locus < data->loci; locus++)
        {
            for (pop=0; pop < data->numpop; pop++)
            {
                if(linenumber>=elements_alloc)
                {
                    elements_alloc += data->loci * data->numpop;
                    elements = (char***) realloc(elements,sizeof(char **) * (size_t) elements_alloc);
                }
                elements[linenumber] = (char **) mycalloc(3,sizeof(char *));
                elements[linenumber][0] = (char *) mycalloc(7, sizeof(char));
                elements[linenumber][1] = (char *) mycalloc(12, sizeof(char));
                elements[linenumber][2] = (char *) mycalloc(LINELENGTH, sizeof(char));
                mysnprintf(elements[linenumber][0],LINESIZE,"%5li ",locus+1); /* every row, no empty cells */
                mysnprintf(elements[linenumber][1],LINESIZE, "%-10.10s ", data->popnames[pop]);
                maxnum = options->randomsubset < data->numind[pop][locus] ? options->randomsubset : data->numind[pop][locus];
                count = 0;//18 characters are already consumed on line, see below
                for(ind=0;ind<maxnum;ind++)
                {
                    index = data->shuffled[pop][locus][ind];
                    if(data->indnames[pop][index][locus][0]=='\0')
		      memcpy(name,data->indnames[pop][index][0],sizeof(char)*(size_t) options->nmlength);
                    else
		      memcpy(name,data->indnames[pop][index][locus],sizeof(char)* (size_t) options->nmlength);
                    remove_trailing_blanks(&name);
                    length = (long) strlen(name);
                    if (count+length < LINELENGTH-18)
                    {
                        count += mysnprintf(elements[linenumber][2] + count,LINESIZE,"%s ",name);
                    }
                    else
                    {
                        mysnprintf(elements[linenumber][2] + count,LINESIZE,"\n");
                        count = 0;
                        linenumber++;
                        if(linenumber>=elements_alloc)
                        {
                            elements_alloc += data->loci * data->numpop;
                            elements = (char***) realloc(elements,sizeof(char **) * (size_t) elements_alloc);
                        }
                        elements[linenumber] = (char **) mycalloc(3,sizeof(char *));
                        elements[linenumber][0] = (char *) mycalloc(7, sizeof(char));
                        elements[linenumber][1] = (char *) mycalloc(12, sizeof(char));
                        elements[linenumber][2] = (char *) mycalloc(LINELENGTH, sizeof(char));
                        mysnprintf(elements[linenumber][0],LINESIZE,"%5li ",locus+1); /* continuation line */
                        mysnprintf(elements[linenumber][1],LINESIZE, "%-10.10s ", data->popnames[pop]);
                        count += mysnprintf(elements[linenumber][2] + count,LINESIZE,"%s ",name);
                    }
                }
                linenumber++;
            }
        }
        pdf_table2(3, (int) linenumber, header, NULL, elements, NULL, 2, 10.0);
        myfree(name);
        myfree(header);
        for (locus=0; locus < linenumber;locus++)
        {
            myfree(elements[locus][0]);
            myfree(elements[locus][1]);
            myfree(elements[locus][2]);
            myfree(elements[locus]);
        }
        myfree(elements);
    }
}

void pdf_print_spectra(world_fmt *world, data_fmt *data, option_fmt *options, MYREAL ***freq, MYREAL ** total, MYREAL *grandtotal, MYREAL *avghet, MYREAL avghet1, long * maxalleles)
{
    char **header;
    char ***elements;
    long mostalleles =0;
    long pop;
    long locus;
    long a;
    long *maxallelepop;
    double page_width;
    MYREAL allfreq;
    long   sublocus;
    long   sublocistart;
    long   sublociend;
    mutationmodel_fmt *s;
    
    long pop1;
    double homo;
    double f;
    double fx;
    double general_homo;
    double v;

    /* for large datasets this allows to not get overwhelmed with the PDF*/
    if (options->tersepdf)
      return;

    //double numdiv = options->newpops_numpop;
    maxallelepop = (long *) mycalloc(data->numpop, sizeof(long));
    charvec2d(&header, data->numpop+2,LINESIZE);
    //print title
    page_width = (double) HPDF_Page_GetWidth(page);
    pdf_print_section_title(&page_width, &page_height, "Allele frequency spectra");
    // loop over loci
    pdf_advance(&page_height);
    // header
    mysnprintf(header[0],LINESIZE,"Allele");
    for(pop1=0; pop1 < data->numpop; pop1++)
    {
        pop = options->newpops[pop1]-1;
        mysnprintf(header[pop1+1],LINESIZE,"Pop%-3li",pop+1);
    }
    mysnprintf(header[pop1+1],LINESIZE,"All");
    for(locus=0; locus < data->allsubloci; locus++)
    {
        s= &world->mutationmodels[locus];
        if(mostalleles < s->numstates)
            mostalleles = s->numstates;
        //if(mostalleles < s->maxalleles)
	//  mostalleles = s->maxalleles;
    }
    // max of alleles + Total + H_exp; this is done for each locus
    elements = (char ***) mycalloc(mostalleles+3, sizeof(char**));
    for(a=0; a < mostalleles+3; a++)
    {
        charvec2d(&elements[a],data->numpop+2, LINESIZE);
    }
    
    for(locus=0; locus < data->loci; locus++)
    {
      memset(maxallelepop,0,sizeof(long)*(size_t) data->numpop);
        /* keep the locus line with its table header and first row */
        if (page_height - 4 * LINESTRETCH < 55.)
            pdf_page_advance_or_not(&page_height, page_height + 1.0);
        pretty_ua_push(HPDF_UA_ROLE_P);
        pretty_ua_begin_content(page);
        pdf_printf(55.,page_height, 'L', "Locus %i",locus+1);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* P: Locus %i */
        pdf_advance(&page_height);
        sublocistart = world->sublocistarts[locus];
        sublociend = world->sublocistarts[locus+1];
        general_homo=0.0;
        for(sublocus=sublocistart;sublocus<sublociend;sublocus++)
        {
            s= &world->mutationmodels[sublocus];
            //for(a=0; a < s->maxalleles; a++)
	    for(a=0; a < s->numstates; a++)
            {
                mysnprintf(elements[a][0],LINESIZE,"%s ",data->allele[sublocus][a]);
                allfreq = 0.0;
                for(pop1=0; pop1 < data->numpop; pop1++)
                {
                    pop = options->newpops[pop1]-1;
                    // freq was constructed using newpop!!
                    if (freq[pop][locus][a]>0.0)
                    {
                        maxallelepop[pop1] += 1;
                        mysnprintf(elements[a][pop1+1],LINESIZE,"%1.3f",freq[pop][sublocus][a]/total[pop][sublocus]);
                        allfreq += freq[pop][sublocus][a];
                    }
                    else
                    {
                        mysnprintf(elements[a][pop1+1],LINESIZE,"  -  ");
                    }
                }
                mysnprintf(elements[a][pop1+1],LINESIZE,"%1.3f",allfreq/grandtotal[sublocus]);
                fx  =  (double) (allfreq/grandtotal[sublocus]);
                general_homo += fx * fx;
            }
            mysnprintf(elements[a][0],LINESIZE,"Alleles");
            for(pop1=0; pop1 < data->numpop; pop1++)
            {
                mysnprintf(elements[a][pop1+1],LINESIZE,"%li",maxallelepop[pop1]);
            }
            //mysnprintf(elements[a][pop1+1],LINESIZE,"%li",s->maxalleles);
	    mysnprintf(elements[a][pop1+1],LINESIZE,"%li",s->numstates);
	    mysnprintf(elements[a+1][0],LINESIZE,"Samplesize");
	    for(pop1=0; pop1 < data->numpop; pop1++)
	      {
		mysnprintf(elements[a+1][pop1+1],LINESIZE,"%li", (long) total[pop1][locus]);
	      }
	    mysnprintf(elements[a+1][pop1+1],LINESIZE,"%li",(long) grandtotal[locus]);
            mysnprintf(elements[a+2][0],LINESIZE,"_H_exp");
            for (pop1 = 0; pop1 < data->numpop; pop1++)
            {
                pop = options->newpops[pop1]-1;
                homo = 0.0;
		long aa;
                for(aa=0;aa<maxalleles[locus];aa++)
                {
		  f = (double) (freq[pop][locus][aa]/total[pop][sublocus]);
                    homo += f*f;
                }
                v = 1.0 - homo;
                //avghet1 += v;
                //avghet[pop1] += v;
                mysnprintf(elements[a+2][pop1+1],LINESIZE,"%5.3f",v);
            }
            mysnprintf(elements[a+2][pop1+1],LINESIZE," %5.3f",1.0-general_homo);
            //avghet1 += 1.0 - general_homo;
            //pdf_table2((int) (data->numpop+2),(int) (s->maxalleles+3), header, NULL, elements, NULL, 2, 10.0);
	    pdf_table2((int) (data->numpop+2),(int) (s->numstates+3), header, NULL, elements, NULL, 2, 10.0);
            pdf_advance(&page_height);
        }
    }
    pretty_ua_push(HPDF_UA_ROLE_P);
    pretty_ua_begin_content(page);
    pdf_printf(55.,page_height, 'L', "Average expected heterozygosity");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* P: Average expected heterozygosity */
    pdf_advance(&page_height);
    for (pop1 = 0; pop1 < data->numpop; pop1++)
    {
      //pop = options->newpops[pop1]-1;
        mysnprintf(elements[0][pop1+1],LINESIZE, "%5.3f ",avghet[pop1] / data->loci);
        //avghetall += avghet[pop1] / data->loci;
    }
    mysnprintf(elements[0][pop1+1],LINESIZE,"%5.3f",avghet1/data->loci);
    strcpy(header[0],"Statistic"); /* a named header cell */
    strcpy(elements[0][0],"_H_exp");
    pdf_table2((int)(data->numpop+2),1, header, NULL, elements, NULL, 2, 10.0);
    free_charvec2d(header);
    for(a=0; a < mostalleles+3; a++)
        free_charvec2d(elements[a]);
    myfree(elements);
    myfree(maxallelepop);
}

///
/// print average temperatures
void pdf_print_averageheat(world_fmt **universe, option_fmt *options)
{
    long t;
    long locus;
    char **header;
    char ***elements;
    //  double position[10] = {55., 100., 150., 200., 250., 300., 350., 400., 450., 500.};
    double page_width;
    const long hc = universe[0]->options->heated_chains;
    charvec2d(&header, 4,LINESIZE);
    //print title
    page_width = (double) HPDF_Page_GetWidth(page);
    if(options->adaptiveheat==NOTADAPTIVE)
      pdf_print_section_title(&page_width, &page_height, "Static temperatures during the run using standard heating");
    else if (options->adaptiveheat==STANDARD)
      pdf_print_section_title(&page_width, &page_height, "Standard average temperatures during the run");
    else
      pdf_print_section_title(&page_width, &page_height, "Bounded average temperatures during the run");
    pdf_advance(&page_height);
    // header
    mysnprintf(header[0],LINESIZE,"Chain");
    mysnprintf(header[1],LINESIZE,"Temperatures");
    mysnprintf(header[2],LINESIZE,"mean log likelihood");
    mysnprintf(header[3],LINESIZE,"log stepping-stone ratio");
    elements = (char ***) mycalloc(options->heated_chains, sizeof(char**));
    for(t=0; t < options->heated_chains; t++)
        charvec2d(&elements[t], 4, LINESIZE);
    for(t=0; t < options->heated_chains; t++)
    {
      //--------
      double nloc=0.0;
      double bfsum = 0.0;
      double ssum = 0.0;
      for(locus = 0; locus < universe[t]->loci; locus++)
	{
	  if(universe[t]->data->skiploci[locus])
	    {
	      continue;
	    }
	  else
	    {
	      nloc += universe[t]->data->locusweight[locus];
	    }
	  bfsum += universe[0]->data->locusweight[locus] * universe[0]->bf[locus * hc + t];
	  ssum += universe[0]->data->locusweight[locus] * (log(universe[0]->steppingstones[locus * hc + t]) + universe[0]->steppingstone_scalars[locus * hc + t]);
	}      
      //--------
      mysnprintf(elements[t][0],LINESIZE,"%5li ",t+1);
      // averageheat is in true-temperature units (1/heat for static heating,
      // a running average of 1/heat for adaptive heating); the collected
      // values, because the MPI master runs no chains
      mysnprintf(elements[t][1],LINESIZE,"%10.5f ",universe[0]->averageheat_collected[t]);
      mysnprintf(elements[t][2],LINESIZE,"%10.5f ", bfsum/nloc);
      mysnprintf(elements[t][3],LINESIZE,"%10.5f ", ssum/nloc);
    }
    pdf_table2( 4, (int) (options->heated_chains), header, NULL, elements, NULL, 2, 10.0);
    pdf_advance(&page_height);
    if (options->adaptiveheat != NOTADAPTIVE)
      {
	pdf_advance(&page_height);
	pretty_ua_push(HPDF_UA_ROLE_P);
	pretty_ua_begin_content(page);
	pdf_printf_next(55., &page_height,"Adaptive heating often fails, if the average temperatures are very close together\n");
	pdf_printf_next(55., &page_height,"try to rerun using static heating! If you want to compare models using marginal\n");
	pdf_printf_next(55., &page_height,"likelihoods then you MUST use static heating\n");
	pretty_ua_end_content(page);
	pretty_ua_pop(); /* P: adaptive heating note */
	pdf_advance(&page_height);
      }
    free_charvec2d(header);
    for(t=0; t < options->heated_chains; t++)
        free_charvec2d(elements[t]);
    myfree(elements);
}

///
/// table frequency of events through time for each locus and all loci
void pdf_print_eventtime_table(world_fmt *world)
{
    double   page_width;
    double   w;
    long    i;
    long    j;
    long    j0;
    long    frompop;
    long    topop;
    long   *eventbinnum;
    long    locus;
    duo   **eventbins;
    double   age;
    char    title[LINESIZE];
    //double   left_margin = 55;
    long     end = world->loci > 1 ? world->loci + 1 : 1;
    long     start = 0;
    mysnprintf(title,LINESIZE,"Distribution of events trough time");
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    
    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0,0,0);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);

    /* for large datasets this allows to not get overwhelmed with the PDF*/
    if (world->options->tersepdf)
      {       
	start = end - 1;
      }
    for(locus=start;locus < end; locus++)
    {
        if(locus<world->loci)
        {
            if(world->data->skiploci[locus])
                continue;
        }
        eventbins = world->mighistloci[locus].migeventbins;
        eventbinnum = world->mighistloci[locus].migeventbinnum;
        // population sizes
        for(j0=0; j0 < world->numpop2 + world->bayes->mu + 2 * world->species_model_size; j0++)
        {
            if(!shortcut(j0,world,&j))
            {
                pdf_advance(&page_height);
                /* own Table per (locus, parameter); label + symbol line is its Caption */
                pretty_ua_push(HPDF_UA_ROLE_TABLE);
                pretty_ua_push(HPDF_UA_ROLE_CAPTION);
                pretty_ua_begin_content(page);
                if(locus == world->loci)
                    pdf_printf(left_margin, page_height, 'L' , "All loci");
                else
                    pdf_printf(left_margin, page_height, 'L' , "Locus %li:",locus);
                if(j0 < world->numpop)
                    symbol_Theta(left_margin+80, page_height, 12, j0+1);
                else
                {
		  if(j < world->numpop2)
		    {
		      m2mm (j0, world->numpop, &frompop, &topop);
		      symbol_M(left_margin+80, page_height, 12, frompop+1, topop+1, world->options->usem);
		    }
		  else
		    {
		      if(world->bayes->mu && j==world->numpop2)
			{
			  pretty_ua_end_content(page);
			  pretty_ua_pop(); /* CAPTION */
			  pretty_ua_pop(); /* TABLE */
			  continue; //rate
			}
		      species_fmt * s = get_which_species_model(j,world->species_model,world->species_model_size);
		      if ( j == s->paramindex_mu)
			symbol_D(left_margin+80, page_height, 12, s->from+1, s->to+1);
		      else
			{
			  pretty_ua_end_content(page);
			  pretty_ua_pop(); /* CAPTION */
			  pretty_ua_pop(); /* TABLE */
			  continue;
			}
		    }
		}
		pretty_ua_end_content(page);
		pretty_ua_pop(); /* CAPTION */
		pdf_advance(&page_height);
                pretty_ua_push(HPDF_UA_ROLE_TR);
                pretty_ua_push(HPDF_UA_ROLE_TH);
                pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
                pretty_ua_begin_content(page);
                pdf_printf(left_margin, page_height, 'L', "Time");
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TH: Time */
                pretty_ua_push(HPDF_UA_ROLE_TH);
                pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
                pretty_ua_begin_content(page);
                pdf_printf(left_margin + 200, page_height, 'L', "Frequency of visit");
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TH: Frequency of visit */
                pretty_ua_push(HPDF_UA_ROLE_TH);
                pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
                pretty_ua_begin_content(page);
                pdf_printf(left_margin + 400, page_height, 'L', "MRCA frequency");
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TH: MRCA frequency */
                pretty_ua_pop(); /* TR: header */
                pdf_advance_half(&page_height);
                pretty_ua_begin_artifact(page);
                pdf_draw_line(50, page_height, page_width-50, page_height);
                pretty_ua_end_artifact(page);
                pdf_advance(&page_height);
                age = (double) (-world->mighistloci[locus].eventbinsize/2.);
                for(i = 0; i < eventbinnum[j]; i++)
                {
                    age += world->mighistloci[locus].eventbinsize;
                    pretty_ua_push(HPDF_UA_ROLE_TR);
                    pretty_ua_push(HPDF_UA_ROLE_TD);
                    pretty_ua_begin_content(page);
                    pdf_printf(left_margin, page_height, 'L', "%10.10f", age);
                    pretty_ua_end_content(page);
                    pretty_ua_pop(); /* TD: Time */
                    pretty_ua_push(HPDF_UA_ROLE_TD);
                    pretty_ua_begin_content(page);
                    pdf_printf(left_margin+200, page_height, 'L', "%8.5f", (MYREAL) eventbins[j][i][0]);
                    pretty_ua_end_content(page);
                    pretty_ua_pop(); /* TD: Frequency of visit */
                    pretty_ua_push(HPDF_UA_ROLE_TD);
                    pretty_ua_begin_content(page);
                    pdf_printf(left_margin+400, page_height, 'L', "%8.5f", (MYREAL) eventbins[j][i][1]);
                    pretty_ua_end_content(page);
                    pretty_ua_pop(); /* TD: MRCA frequency */
                    pretty_ua_pop(); /* TR */
                    pdf_advance(&page_height);
                }
                pretty_ua_begin_artifact(page);
                pdf_draw_line(50, page_height, page_width-50, page_height);
                pretty_ua_end_artifact(page);
                pretty_ua_pop(); /* TABLE */
                pdf_advance(&page_height);
            }
        }
    }
}
///
/// average and median time for a events
void pdf_print_time_table(world_fmt *world,
                          double *meantime, double *mediantime, double *stdtime, double *freq,
                          boolean mrca)
{
    double   page_width;
    double   w;
    long    pop;
    long pop0;
    long    lp;
    long    frompop;
    long    topop;
    long    locus;
    // stride of meantime/freq/...: print_mighist_output()'s npp, includes grownum
    long    npall = world->numpop2+world->species_model_size * 2 + world->bayes->mu + world->grownum;
    char    title[LINESIZE];
    //double   left_margin = 55;
    long     end = world->loci > 1 ? world->loci + 1: 1;
    long     start = 0;
    boolean  has_rows;

    if(mrca)
        mysnprintf(title,LINESIZE,"Time and probability of location of most recent common ancestor");
    else
        mysnprintf(title,LINESIZE,"Summary statistics of events through time");
    pdf_new_page("");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    
    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0,0,0 );
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    if (world->options->tersepdf)
      {
	start = end - 1;
      }
    for(locus=start;locus < end; locus++)
    {
        if(world->data->skiploci[locus])
            continue;
        
        //xcode eventbins = world->mighistloci[locus].migeventbins;
        //xcode eventbinnum = world->mighistloci[locus].migeventbinnum;
        
        /* any rows for this locus? (same tests as the row loop below) */
        has_rows = FALSE;
        for (pop0 = (world->options->mighist_all ? 0 : world->numpop);
             pop0 <  (mrca ? world->numpop : npall) && !has_rows; pop0++)
          {
            if(shortcut(pop0, world,&pop))
              continue;
            if (pop0 >= world->numparamcumvec[SPLITSTDPRIOR] && pop0 < world->numparamcumvec[GROWTHPRIOR])
              continue; // growth rates have no events
            if(pop >= world->numpop2)
              {
                species_fmt * s;
                if (pop==world->numpop2 && world->bayes->mu)
                  continue;
                s = get_which_species_model(pop,world->species_model, world->species_model_size);
                if (s == NULL || pop != s->paramindex_mu)
                  continue;
              }
            if (freq[locus * npall + pop] > 0.0)
              has_rows = TRUE;
          }
        pdf_advance(&page_height);
        if (!has_rows)
          {
            pretty_ua_push(HPDF_UA_ROLE_P);
            pretty_ua_begin_content(page);
            if(locus == world->loci)
                pdf_printf(left_margin, page_height, 'L' , "All loci: no events recorded");
            else
                pdf_printf(left_margin, page_height, 'L' , "Locus %li: no events recorded",locus+1);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* P */
            pdf_advance(&page_height);
            continue;
          }
        /* own Table per locus; the locus line is its Caption, the column
           group labels above the rule are decoration, the header row names
           every column */
        pretty_ua_push(HPDF_UA_ROLE_TABLE);
        pretty_ua_push(HPDF_UA_ROLE_CAPTION);
        pretty_ua_begin_content(page);
        if(locus == world->loci)
            pdf_printf(left_margin, page_height, 'L' , "All loci");
        else
            pdf_printf(left_margin, page_height, 'L' , "Locus %li",locus+1);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* CAPTION */
        pdf_advance(&page_height);
        pretty_ua_begin_artifact(page);
        if(!mrca)
            pdf_printf(left_margin, page_height, 'L', "Population");
        pdf_printf(left_margin + 100, page_height, 'L', "Time");
        pdf_advance_half(&page_height);
        pdf_draw_line(left_margin + 100, page_height, left_margin+390, page_height);
        pretty_ua_end_artifact(page);
        pdf_advance(&page_height);
        pretty_ua_push(HPDF_UA_ROLE_TR);
        if(!mrca)
        {
            pretty_ua_push(HPDF_UA_ROLE_TH);
            pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
            pretty_ua_begin_content(page);
            pdf_printf(left_margin, page_height, 'L', "From");
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TH: From */
            pretty_ua_push(HPDF_UA_ROLE_TH);
            pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
            pretty_ua_begin_content(page);
            pdf_printf(left_margin + 50, page_height, 'L', "To");
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TH: To */
        }
        else
        {
            pretty_ua_push(HPDF_UA_ROLE_TH);
            pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
            pretty_ua_begin_content(page);
            pdf_printf(left_margin, page_height, 'L', "Population");
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* TH: Population */
        }
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        pretty_ua_begin_content(page);
        pdf_printf(left_margin + 100, page_height, 'L', "Average");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: Average */
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        pretty_ua_begin_content(page);
        pdf_printf(left_margin + 200, page_height, 'L', "Median");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: Median */
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        pretty_ua_begin_content(page);
        pdf_printf(left_margin + 300, page_height, 'L', "Std");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: Std */
        pretty_ua_push(HPDF_UA_ROLE_TH);
        pretty_ua_set_table_header_scope(HPDF_UA_SCOPE_COLUMN);
        pretty_ua_begin_content(page);
        pdf_printf(left_margin + 400, page_height, 'L', "Frequency");
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* TH: Frequency */
        pretty_ua_pop(); /* TR: header */
        pdf_advance_half(&page_height);
        pretty_ua_begin_artifact(page);
        pdf_draw_line(50, page_height, page_width-50, page_height);
        pretty_ua_end_artifact(page);
        pdf_advance(&page_height);
        for (pop0 = (world->options->mighist_all ? 0 : world->numpop);
             pop0 <  (mrca ? world->numpop : npall); pop0++)
	  {
	    if(shortcut(pop0, world,&pop))
	      {
		continue;
	      }
	    if (pop0 >= world->numparamcumvec[SPLITSTDPRIOR] && pop0 < world->numparamcumvec[GROWTHPRIOR])
	      continue; // growth rates have no events
	    if(pop<world->numpop2)
	      m2mm(pop, world->numpop, &frompop, &topop);
	    else
	      {
		if (pop==world->numpop2 && world->bayes->mu)
		  {
		    warning("Table of events for rates is not implemented");
		    continue;
		  }
		else
		  {
		    species_fmt * s = get_which_species_model(pop,world->species_model, world->species_model_size);
		    if (s != NULL && pop == s->paramindex_mu)
		      {
			frompop = s->from;
			topop = s->to;
		      }
		    else
		      continue;
		  }
	      }

            lp = locus * npall + pop;
            if(freq[lp]>0.0)
            {
                pretty_ua_push(HPDF_UA_ROLE_TR);
                pretty_ua_push(HPDF_UA_ROLE_TD);
                pretty_ua_begin_content(page);
                pdf_printf(left_margin,       page_height, 'L', "%li",frompop+1);
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TD: From */
                if(!mrca)
                {
                    pretty_ua_push(HPDF_UA_ROLE_TD);
                    pretty_ua_begin_content(page);
                    pdf_printf(left_margin + 50,  page_height, 'L', "%li", topop+1);
                    pretty_ua_end_content(page);
                    pretty_ua_pop(); /* TD: To */
                }
                pretty_ua_push(HPDF_UA_ROLE_TD);
                pretty_ua_begin_content(page);
                pdf_printf(left_margin + 100, page_height, 'L', "%f", meantime[lp]);
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TD: Average */
                pretty_ua_push(HPDF_UA_ROLE_TD);
                pretty_ua_begin_content(page);
                pdf_printf(left_margin + 200, page_height, 'L', "%f", mediantime[lp]);
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TD: Median */
                pretty_ua_push(HPDF_UA_ROLE_TD);
                pretty_ua_begin_content(page);
                pdf_printf(left_margin + 300, page_height, 'L', "%f", stdtime[lp]);
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TD: Std */
                pretty_ua_push(HPDF_UA_ROLE_TD);
                pretty_ua_begin_content(page);
                pdf_printf(left_margin + 400, page_height, 'L', "%f", freq[lp]);
                pretty_ua_end_content(page);
                pretty_ua_pop(); /* TD: Frequency */
                pretty_ua_pop(); /* TR */
                pdf_advance(&page_height);
            }
        }
        pretty_ua_pop(); /* TABLE */
        pdf_advance(&page_height);
    }
}


///
/// plot event histograms
void
pdf_histogram_legend(void)
{
    double   page_width;
    double   lx;
    double   w;
    char    title[LINESIZE];
    
    // add a new page for the legend
    pdf_new_page("");
    mysnprintf(title,LINESIZE,"%s","Legend for Skyline and Event plots");
    HPDF_Page_SetFontAndSize (page, helvob, 16.0);
    w = (double) HPDF_Page_TextWidth(page, title);
    
    /* Start to print text. */
    page_height = (double) HPDF_Page_GetHeight(page);
    page_width = (double) HPDF_Page_GetWidth(page);
    pretty_ua_push(HPDF_UA_ROLE_H2);
    pretty_ua_begin_content(page);
    pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* H2: title */
    HPDF_Page_SetRGBStroke(page, 0.f, 0.f, 0.f);
    page_height -= 126;
    pretty_ua_begin_artifact(page);
    pdf_draw_line(50, page_height, page_width-50, page_height);
    pretty_ua_end_artifact(page);
    HPDF_Page_SetFontAndSize (page, helv, 10.0);
    pretty_ua_push(HPDF_UA_ROLE_SECT);
    pretty_ua_begin_content(page);
    // first histogram position
    pdf_advance(&page_height);
    lx = 60;
    pdf_printf_next(lx-5, &page_height, "Skyline plots:");
    pdf_printf_next(lx, &page_height, "Skyline plots visualize the changes of population sizes and migration rates through time");
    pdf_printf_next(lx, &page_height, "(today is on the left side and time is measured into the past). Time is in expected");
    pdf_printf_next(lx, &page_height, "mutations (per site for DNA, per locus for other data), the same scale as divergence times.");
    pdf_printf_next(lx, &page_height, "Time in generations = time / mutation rate per generation; time in years = generations /");
    pdf_printf_next(lx, &page_height, "generations per year (= time / mutation rate per year).");
    pdf_advance(&page_height);
    pdf_printf_next(lx, &page_height, "With estimated mutation rate only the combined rate modifier is plotted.");
    pdf_printf_next(lx, &page_height, "[this will change to  mutation rate plot].");
    pdf_advance(&page_height);
    pdf_printf_next(lx, &page_height, "In each time bin the value is the maximum-likelihood value of a parameter that is constant");
    pdf_printf_next(lx, &page_height, "in the bin, given the sampled genealogies (generalized skyline): Theta = sum k(k-1)dt over");
    pdf_printf_next(lx, &page_height, "the coalescences in the bin, M = migrations / sum k dt (k lineages, dt time in the bin).");
    pdf_printf_next(lx, &page_height, "The gray bars cover 1.96 * standard error up and down (value / sqrt(events per genealogy),");
    pdf_printf_next(lx, &page_height, "file skylinefile). The bar with different shades of gray on top of each plot shows the");
    pdf_printf_next(lx, &page_height, "number of events in the bin: white means very few, black many thousands.");
    pdf_advance(&page_height);
    pdf_printf_next(lx, &page_height, "On some plots one can see red squares below the grayscale bar, these suggest that either the");
    pdf_printf_next(lx, &page_height, "upper quantile and/or the main value was higher than the visible part of the  axis.");
    pdf_advance(&page_height);
    pdf_advance(&page_height);
    
    pdf_printf_next(lx-5, &page_height, "Event histograms:");
    pdf_printf_next(lx, &page_height, "All accepted events (migration events, coalescent events) are recorded and their frequency");
    pdf_printf_next(lx, &page_height, "are shown as histograms over time with recent time on the left side. The frequency plots of");
    pdf_printf_next(lx, &page_height, "populations with constant size and constant immigration rates show histograms that are similar");
    pdf_printf_next(lx, &page_height, "to exponential distribution, if the populations come from a divergence model without migration");
    pdf_printf_next(lx, &page_height, "then the frequency of migration events can show a peak in the past.");
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* SECT */
}

void pdf_print_haplotype_title(void)
{
    //  page_height = HPDF_Page_GetHeight(page);
    double page_width = (double) HPDF_Page_GetWidth(page);
    pdf_print_section_title(&page_width, &page_height, "Haplotype states and probabilities");
}

void pdf_print_endline(void)
{
    pdf_advance(&page_height);
}
//
// print haplotype states
void pdf_print_haplotypes2(char *buffer, long buflen)
{
    
  //double left_margin  = 55.;
    double right_margin = (double) HPDF_Page_GetWidth(page) - 55.0;
    long b=0;
    double x=left_margin;
    double namewidth = (double) HPDF_Page_TextWidth(page, "0123456789  ");
    pretty_ua_push(HPDF_UA_ROLE_SECT);
    pretty_ua_begin_content(page);
    for(b=0;b<buflen;b++)
    {
        char bufchar = buffer[b];
        switch(bufchar)
        {
            case '\t':
                x = left_margin + namewidth;
                break;
            case '\n':
                if(buffer[b+1]=='\t')
                    x = left_margin + namewidth;
                else
                    x = left_margin;
                pdf_advance(&page_height);
                break;
            default:
                pdf_putc(&x, &page_height, left_margin, right_margin, bufchar);
                break;
        }
    }
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* SECT */
}

/*
 void pdf_print_haplotypes(world_fmt *world)
 {
 long locus;
 long ind;
 
 //  for(locus=0;locus<world->loci;locus++)
 //  {
 //    for(ind=0; ind<world->data->haplotyping_numind[locus];ind++)
 //	{
 pdf_print_haplotypes2(world->data->haplotyping_buffer[locus][ind],world->data->haplotyping_buflen[locus][ind]);
 //	}
 // }
 }
 */


#ifdef BEAGLE
void print_beagle_resources_pretty(BeagleInstanceDetails instDetails)
{
    pdf_advance(&page_height);
    pdf_print_contents_at(left_margin, page_height,"Likelihood calculator using HMSBEAGLE:");
    pdf_advance(&page_height);
    pdf_printf(left_margin, page_height, 'L', "\tRsrc Name : %s", instDetails.resourceName);
    pdf_advance(&page_height);
    pdf_printf(left_margin, page_height, 'L', "\tImpl Name : %s\n", instDetails.implName);
    pdf_advance(&page_height);
}
#endif

///
///
void findminmax(double *vals, const long n, double *min, double *max)
{
    long i;
#ifdef WINDOWS
    *min = 1000000;
    *max = -1000000;
#else
    *min = (double) HUGE;
    *max = (double) -HUGE;
#endif
    for(i=0; i < n; i++)
    {
        double v = (double) vals[i];
        if(*min > v)
            *min = v;
        if(*max < v)
            *max = v;
    }
    //  printf("min=%f, max=%f\n",*min,*max);
}

///
/// Line plot assumes that x and y are a series of coordinates, connection with a colored line with given thickness, dots are marked in color
void pdf_linedotplot(long n, double *x, double *y, double dotcolor[], double linecolor[], MYREAL linethickness, double width, double height, boolean has_dots, boolean has_line)
{
    double minx;
    double miny;
    double maxx;
    double maxy;
    //  double page_width = HPDF_Page_GetWidth(page);
    double lx = 100;
    double ly = page_height - height;
    long i;
    float red = (float) linecolor[0];
    float green = (float) linecolor[1];
    float blue = (float) linecolor[2];
    double xrange;
    double yrange;
    page_height = ly;
    pdf_advance(&page_height);
    /* no callers; tagged as one Figure for completeness */
    pretty_ua_push(HPDF_UA_ROLE_FIGURE);
    pretty_ua_set_alt_text("Line and dot plot.");
    pretty_ua_begin_content(page);
    findminmax(x, n, &minx, &maxx);
    findminmax(y, n, &miny, &maxy);
    pdf_create_axes(VERTICAL, miny, maxy, 5, lx, ly, height);
    pdf_create_axes(HORIZONTAL, minx , maxx, 9, lx, ly, width);
    if(has_line)
    {
      HPDF_Page_SetLineWidth(page, (float) linethickness);
        HPDF_Page_SetRGBStroke(page, red, green, blue);
        xrange = maxx - minx;
        yrange = maxy - miny;
        width /= xrange;
        height/= yrange;
        for(i=0; i < n-1; i++)
        {
            pdf_draw_line(lx+(x[i]-minx)*width, ly+(y[i]-miny)*height,lx+(x[i+1]-minx)*width,ly+(y[i+1]-miny)*height);
        }
        HPDF_Page_SetRGBStroke(page, 0.f,0.f,0.f);//reset to black
    }
    if(has_dots)
    {
        for(i=0; i < n; i++)
        {
            pdf_print_dot(lx+(x[i]-minx)*width, ly+(y[i]-miny)*height, 3, SQUARE, dotcolor);
        }
    }
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* FIGURE */
}


/*
 ==============================================================================
 Likelihood ratio tests
 ==============================================================================
 Over all loci
 Legend for the LRT tables
 -------------------------------------------------------------------------------
 Null-Hypothesis: your test model         | Log(likelihood) of test model
 =same=                                   | Log(likelihood) of full model
 full model (the model under which the    | Likelihood ratio test value
 genealogies were sampled)                | Degrees of freedom of test
 [Theta values are on the diagonal of the | Probability*
 Migration matrix, migration rates are    | Probability**
 specified as M]                          | Akaike's Information Criterion***
 | Number of parameters used
 -------------------------------------------------------------------------------
 *) Probability under the assumption that parameters have range -Inf to Inf
 **) Probability under the assumption that parameters have range 0 to Inf
 ***) AIC: the smaller the value the better the model
 [the full model has AIC=-2.396909, num(param)=4]
 */
//#define OFFSET 300
//#define OFFSET2 280
//#define ADDED 70

// citations
void pdf_print_citation(char type[],world_fmt *world)
{
    char mytype = type[0];
    /* one Sect for the heading line plus the entries below */
    pretty_ua_push(HPDF_UA_ROLE_SECT);
    pretty_ua_begin_content(page);
    pdf_printf(left_margin, page_height,'L',"%s","Citation suggestions:"); 
    pdf_advance(&page_height);
    switch(mytype)
    {
        case 'M': // marginal likelihood
            pdf_printf(left_margin, page_height,'L',"Beerli P. and M. Palczewski, 2010. Unified framework to evaluate panmixia and migration direction among");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    multiple sampling locations, Genetics, 185: 313-326.");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"Palczewski M. and P. Beerli, 2014. Population model comparison using multi-locus datasets.");
	    pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    In M.-H. Chen, L. Kuo, and P. O. Lewis, editors, Bayesian Phylogenetics: Methods, ");
	    pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    Algorithms, and Applications, pages 187-200. CRC Press, 2014.");
            //pdf_advance(&page_height);
            //pdf_printf(left_margin, page_height,'L',"Xie W., P. O. Lewis, Y. Fan, L. Kuo, and M.-H. Chen. 2011. Improving marginal likelihood");
	    //pdf_advance(&page_height);
            //pdf_printf(left_margin, page_height,'L',"    estimation for Bayesian phylogenetic model selection. Systematic Biology, 60(2):150-160, 2011.");
	    pdf_advance(&page_height);
            break;
        case 'L': // maximum likelihood
            pdf_printf(left_margin, page_height,'L',"Beerli P., 1998. Estimation of migration rates and population sizes in geographically structured populations.");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    In Advances in Molecular Ecology, G. R. Carvalho, ed., vol. 306 of NATO sciences series, Series A: Life sciences,");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    ISO Press, Amsterdam, pp. 39-53.");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"Beerli P. and J. Felsenstein, 1999. Maximum-likelihood estimation of migration rates and effective population");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    numbers in two populations using a coalescent approach, Genetics, 152:763-773.");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"Beerli P. and J. Felsenstein, 2001. Maximum likelihood estimation of a migration matrix and effective ");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    population sizes in n subpopulations by using a coalescent approach, Proceedings of the National Academy ");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    of Sciences of the United States of America, 98: p. 4563-4568.");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"Beerli P., 2007. Estimation of the population scaled mutation rate from microsatellite data,");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    Genetics, 177:1967-1968.");
            pdf_advance(&page_height);
            if (world->options->datatype=='m' || world->options->datatype=='s')
            {
                pdf_printf(left_margin, page_height,'L',"Beerli P., 2007. Estimation of the population scaled mutation rate from microsatellite data,");
                pdf_advance(&page_height);
                pdf_printf(left_margin, page_height,'L',"    Genetics, 177:1967-1968.");
                pdf_advance(&page_height);
            }
        case 'B': // Bayesian inference
            pdf_printf(left_margin, page_height,'L',"Beerli P., 2006. Comparison of Bayesian and maximum-likelihood inference of population genetic parameters.");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    Bioinformatics 22:341-345");
            pdf_advance(&page_height);

	    pdf_printf(left_margin, page_height,'L',"Beerli, P., H. Ashki, S. Mashayekhi, and M. Palczewski, 2022. Population divergence time estimation");
	    pdf_advance(&page_height);
	    pdf_printf(left_margin, page_height,'L',"   using individual lineage label switching. G3 Genes-Genomes-Genetics, 12(4), 02 2022.");
            pdf_advance(&page_height);
	    
            if (world->options->datatype=='m' || world->options->datatype=='s')
            {
                pdf_printf(left_margin, page_height,'L',"Beerli P., 2007. Estimation of the population scaled mutation rate from microsatellite data,");
                pdf_advance(&page_height);
                pdf_printf(left_margin, page_height,'L',"    Genetics, 177:1967-1968.");
                pdf_advance(&page_height);
            }
            pdf_printf(left_margin, page_height,'L',"Beerli P., 2009. How to use MIGRATE or why are Markov chain Monte Carlo programs difficult to use?");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    In Population Genetics for Animal Conservation, G. Bertorelle, M. W. Bruford, H. C. Hauffe, A. Rizzoli,");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    and C. Vernesi, eds., vol. 17 of Conservation Biology, Cambridge University Press, Cambridge UK, pp. 42-79.");
            pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"Beerli, P., S. Mashayekhi, M. Sadeghi, M. Khodaei, and K. Shaw, 2019. Population genetic inference with migrate.");
	    pdf_advance(&page_height);
            pdf_printf(left_margin, page_height,'L',"    Current Protocols in Bioinformatics, 68(1):e87.");
	    pdf_advance(&page_height);
    }
    pretty_ua_end_content(page);
    pretty_ua_pop(); /* SECT */
}

void pdf_report_unassigned(world_fmt *world)
{
    long i;
    long idi;
    long locus;
    long pop;
    MYREAL sum = 0.0;
    MYREAL lsum;
    MYREAL *total;
    MYREAL totalsum;
    char *key;
    char **header;
    char **header2;
    long a;
    double w;
    char ***elements;
    char ***elements_sum;
    char *title;
    double page_width;
    long siz;
    long siz_sum;
    long ii;
    long z;
    if (world->has_unassigned)
    {
        siz_sum = world->unassignednum;
        siz = world->unassignednum*(world->loci+1);
        total = (MYREAL *) mycalloc(world->numpop, sizeof(MYREAL));
        charvec2d(&header, 2* (2 + world->numpop),STRSIZE);
        header2 = header + 2 + world->numpop;
        elements = (char ***) mycalloc(siz, sizeof(char**));
        for(a=0; a<siz;a++)
            charvec2d(&elements[a],  2 + world->numpop, STRSIZE );
        elements_sum = (char ***) mycalloc(siz_sum, sizeof(char**));
        for(a=0; a<siz_sum;a++)
            charvec2d(&elements_sum[a],  2 + world->numpop, STRSIZE );
        /* one header row: the summary table leaves out the locus column
           (header2 holds its header, its rows start at element 1) */
        mysnprintf(header[0],LINESIZE,"Individual");
        mysnprintf(header[1],LINESIZE,"Locus");
        mysnprintf(header2[0],LINESIZE,"Individual");
        for (pop=0;pop<world->numpop;pop++)
        {
            mysnprintf(header[2+pop],LINESIZE,"Pop. %li",pop+1);
            mysnprintf(header2[1+pop],LINESIZE,"Pop. %li",pop+1);
        }
        ii=0;
        z=0;
        for (i=1;i<world->unassignednum;i++)
        {
            key = world->unassigned[i]->key;
            memset(total,0,sizeof(MYREAL)*(size_t) world->numpop);
            for (locus=0;locus<world->loci;locus++)
            {
                mysnprintf(elements[ii*(world->loci+1)+locus][0],LINESIZE, "%-10.10s",key);
                sum = 0.0;
                for (pop=0;pop<world->numpop;pop++)
                {
                    sum += world->unassigned[i]->probloc[INDIX(world->numpop,locus,pop)];
                }
                mysnprintf(elements[ii*(world->loci+1)+locus][1],LINESIZE, "%8li",locus+1);
                for (pop=0;pop<world->numpop;pop++)
                {
                    idi = INDIX(world->numpop,locus,pop);
                    mysnprintf(elements[ii*(world->loci+1)+locus][pop+2],LINESIZE, "%5.3f", world->unassigned[i]->probloc[idi]/sum);
                    total[pop] += log(world->unassigned[i]->probloc[idi]/sum);	          
                }
            }
            totalsum = 0.0;
            for (pop=0;pop<world->numpop;pop++)
            {
                totalsum += exp(total[pop]);
            }
            lsum = log(totalsum);
            mysnprintf(elements[ii*(world->loci+1)+locus][0],LINESIZE, "%-10.10s",key);
            mysnprintf(elements[ii*(world->loci+1)+locus][1],LINESIZE, "     All  ");
            mysnprintf(elements_sum[z][0],LINESIZE, "%-10.10s",key);
            for (pop=0;pop<world->numpop;pop++)
            {
                mysnprintf(elements[ii*(world->loci+1)+locus][pop+2],LINESIZE, "%5.3f", exp(total[pop]-lsum));
                mysnprintf(elements_sum[z][pop+1],LINESIZE, "%5.3f", exp(total[pop]-lsum));
            }
            z++;
            ii++;
        }
        // short table
        title = (char *) mycalloc(LINESIZE, sizeof(char));
        mysnprintf(title,LINESIZE, "Summary Assignment of Individuals to Populations");
        pdf_new_page("");
        HPDF_Page_SetFontAndSize (page, helvob, 16.0);
        w = (double) HPDF_Page_TextWidth(page, title);      
        /* Start to print text. */ 
        page_height = (double) HPDF_Page_GetHeight(page);
        page_width = (double) HPDF_Page_GetWidth(page);
        pretty_ua_push(HPDF_UA_ROLE_H2);
        pretty_ua_begin_content(page);
        pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
        pretty_ua_end_content(page);
        pretty_ua_pop(); /* H2: title */
        HPDF_Page_SetRGBStroke(page, 0,0,0);
        page_height -= 126;
        pretty_ua_begin_artifact(page);
        pdf_draw_line(50, page_height, page_width-50, page_height);
        pretty_ua_end_artifact(page);
        HPDF_Page_SetFontAndSize (page, helv, 10.0);
        pdf_advance(&page_height);
        pdf_advance(&page_height);
        pdf_table2((int)(world->numpop+1), (int) z, header2, NULL, elements_sum, NULL, 2, 10.0);      
        //long table
        if (world->loci>1)
        {
            mysnprintf(title,LINESIZE, "Detailed Assignment of Individuals to Populations");
            pdf_new_page("");
            HPDF_Page_SetFontAndSize (page, helvob, 16.0);
            w = (double) HPDF_Page_TextWidth(page, title);      
            page_height = (double) HPDF_Page_GetHeight(page);
            page_width = (double) HPDF_Page_GetWidth(page);
            pretty_ua_push(HPDF_UA_ROLE_H2);
            pretty_ua_begin_content(page);
            pdf_print_contents_at((page_width - w)/2, page_height - 100, title);
            pretty_ua_end_content(page);
            pretty_ua_pop(); /* H2: title */
            HPDF_Page_SetRGBStroke(page, 0,0,0);
            page_height -= 126;
            pretty_ua_begin_artifact(page);
            pdf_draw_line(50, page_height, page_width-50, page_height);
            pretty_ua_end_artifact(page);
            HPDF_Page_SetFontAndSize (page, helv, 10.0);
            pdf_advance(&page_height);
            pdf_advance(&page_height);
            pdf_table2((int) ( world->numpop+2), (int) (ii*(world->loci+1)), header, NULL, elements, NULL, 2, 10.0);      
        }
        myfree(total);
        free_charvec2d(header);
        for(a=0; a < siz; a++)
            free_charvec2d(elements[a]);
        myfree(elements);
        for(a=0; a < siz_sum; a++)
            free_charvec2d(elements_sum[a]);
        myfree(elements_sum);
        myfree(title);
    }
}


//#endif /*end of PRETTY*/
