/*************************************************************
*  This file is part of the Surface Evolver source code.     *
*  Programmer:  Ken Brakke, brakke@susqu.edu                 *
*************************************************************/


/******************************************************************
*
*    file:        knot1.c
*
*    Contents:  Functions calculating knot energy and its gradient
*
*                  Has both equilibrium charge distribution
*                  (for use with length constraint) and
*                  uniform charge disitribution.
*      Also has thickness (ropelength) added 01Jun by JMS
*/

#include "include.h"

/* for accessing knot energy exponent as adjustable parameter */
int exponent_param;  /* parameter number */
#define KNOTPOWER_NAME "knot_power"  /* name in datafile */

static int ke_power_flag; /* 0: real, 1: integer, -1: log */
static int ke_power_i;        /* half of even integer power */
static int ke_power_l;        /* log_2 of power */
static REAL ke_power;         /* half of power */

#define CHARGE_ATTR_NAME "node_charge"
int charge_attr = -1;

/* prototypes to keep some compilers happy */
REAL radp(REAL *, REAL *, REAL *);
REAL dradp(REAL*, REAL*, REAL*, REAL*, REAL);
void xfacet_knot_energy_init(int,struct method_instance *);
REAL xfacet_knot_energy( struct qinfo *);
REAL xfacet_knot_energy_gradient( struct qinfo *);
REAL rad(REAL*,REAL*,REAL*);

/***************************************************************
*
*  function: knot_power_init()
*
*  purpose: initialization for all knot_energies which have variable power
*/

void knot_power_init(
  int mode, /* energy or gradient */
  struct method_instance *mi
)
{
  (void)mode; (void)mi;
  if ( threadflag )
  { /* get edge lengths up to date, since many threads will use each */
    edge_id e_id;
    FOR_ALL_EDGES(e_id)
      calc_edge(e_id);
  }

  charge_attr = find_attribute(VERTEX,CHARGE_ATTR_NAME);
          /* see if charge attribute */

  exponent_param = lookup_global(KNOTPOWER_NAME);
  if ( exponent_param < 0 ) /* missing, so add */
    { exponent_param = add_global(KNOTPOWER_NAME);
      globals(exponent_param)->value.real = 2.0;  /* default */
      globals(exponent_param)->flags |=  ORDINARY_PARAM | RECALC_PARAMETER | ALWAYS_RECALC;
    }
  ke_power = globals(exponent_param)->value.real/2; /* since rr is squared */
  ke_power_i = (int) ke_power;
  ke_power_flag = 0; /* use REAL by default */
  if (ke_power<0.) return; /* don't do anything special for negative powers */
  ke_power_l = (int) (log(ke_power)/log(2.)); /* see if power of 2 */
  if ( fabs(ke_power_l - log(ke_power)/log(2.)) < 1e-8  && ke_power_l <= 20)
    ke_power_flag = -1;
  else if ( fabs(ke_power_i - ke_power) < 1e-12 && ke_power <= 150)
    ke_power_flag = 1;
} // end knot_power_init()

#define ke_pow(r,p) \
 {if (ke_power_flag>0) {int i; for (p = r,i=1; i<ke_power_i; i++) p *= r;}\
  else if (ke_power_flag<0) {int i; for (p=r,i=0; i<ke_power_l; i++) p *= p;}\
  else p = pow(r,ke_power);}

/**************************************************************
*
*  function: vertex_half_length()
*
*  purpose: length of curve belonging to a vertex, which is half of the 
*           edges next to it. get_vertex_length_star() has all of them.
*/

static REAL vertex_half_length(vertex_id v_id)
{ return get_vertex_length_star(v_id)/2;
} // end vertex_half_length()

/**************************************************************
*
*  function: radp(a, b, c)
*
*  purpose: calculates radius of circle through three points,
*            raised to -2p power (p=ke_power).
*  written to only work in 3d
*/

REAL radp(
  REAL *a, 
  REAL *b, 
  REAL *c
)
{
  REAL vab[3], vbc[3], vca[3];
  REAL lab=0, lbc=0, lca=0, Area=0, rr, temp;
  int i;
  for ( i = 0 ; i < 3 ; i++ ) {
    vab[i] = b[i] - a[i]; lab += vab[i]*vab[i];
    vbc[i] = c[i] - b[i]; lbc += vbc[i]*vbc[i];
    vca[i] = a[i] - c[i]; lca += vca[i]*vca[i];
  }
  /*lab=SDIM_dot(vab,vab); lbc=SDIM_dot(vbc,vbc); lca=SDIM_dot(vca,vca);*/
  /*cross_prod(vca,vab,Ar); Area = SDIM_dot(Ar,Ar);*/
  temp = vca[0]*vab[1]-vca[1]*vab[0]; Area += temp*temp;
  temp = vca[1]*vab[2]-vca[2]*vab[1]; Area += temp*temp;
  temp = vca[2]*vab[0]-vca[0]*vab[2]; Area += temp*temp;
  rr = 4*Area/(lab*lbc*lca); if (rr==0.) return 0;
  ke_pow(rr,temp);
  return temp;
} // end radp()


/**************************************************************
*
*  function: rad(a, b, c)
*
*  purpose: calculates radius of circle through three points,
*            same as radp for p=1;
*  written to only work in 3d
*/

REAL rad(
  REAL *a, 
  REAL *b, 
  REAL *c
)
{
/******
  REAL vab[MAXCOORD], vbc[MAXCOORD], vca[MAXCOORD], Ar[MAXCOORD];
  REAL lab, lbc, lca, Area, rr; int i;
  for ( i = 0 ; i < SDIM ; i++ )
    {vab[i] = b[i] - a[i]; vbc[i] = c[i] - b[i]; vca[i] = a[i] - c[i];}
  lab = SDIM_dot(vab,vab); lbc = SDIM_dot(vbc,vbc); lca = SDIM_dot(vca,vca);
  cross_prod(vca,vab,Ar); Area = SDIM_dot(Ar,Ar);
******/
  REAL vab[3], vbc[3], vca[3];
  REAL lab=0, lbc=0, lca=0, Area=0, temp;
  int i;
  for ( i = 0 ; i < 3 ; i++ ) {
    vab[i] = b[i] - a[i]; lab += vab[i]*vab[i];
    vbc[i] = c[i] - b[i]; lbc += vbc[i]*vbc[i];
    vca[i] = a[i] - c[i]; lca += vca[i]*vca[i];
  }
  temp = vca[0]*vab[1]-vca[1]*vab[0]; Area += temp*temp;
  temp = vca[1]*vab[2]-vca[2]*vab[1]; Area += temp*temp;
  temp = vca[2]*vab[0]-vca[0]*vab[2]; Area += temp*temp;
/*****/
  return sqrt(lab*lbc*lca/(4*Area));
} // end 

/**************************************************************
*
*  function: dradp()
*
*  purpose: calculates gradient, w.r.t. a, of radp(a,b,c)
*       and adds it (times mult) to result; returns radp (times mult).
*  written to only work in 3d
*/

REAL dradp(
  REAL *a, 
  REAL *b, 
  REAL *c, 
  REAL *result, 
  REAL mult
)
{
  REAL vab[3], vbc[3], vca[3], Ar[3], tmp[3];
  REAL lab=0, lbc=0, lca=0, Area, rp, rr;
  int i;
  for ( i = 0 ; i < 3 ; i++ ) {
    vab[i] = b[i] - a[i]; lab += vab[i]*vab[i];
    vbc[i] = c[i] - b[i]; lbc += vbc[i]*vbc[i];
    vca[i] = a[i] - c[i]; lca += vca[i]*vca[i];
  }
  /*lab=SDIM_dot(vab,vab); lbc=SDIM_dot(vbc,vbc); lca=SDIM_dot(vca,vca);*/
  cross_prod(vca,vab,Ar); Area = SDIM_dot(Ar,Ar);

  rr = 4*Area/(lab*lbc*lca); if (rr==0.) return 0;
  ke_pow(rr,rp); rp *= mult;
  mult = -2*ke_power*rp; cross_prod(vbc,Ar,tmp);
  for ( i = 0 ; i < SDIM ; i++ )
    result[i] += mult*(vca[i]/lca - vab[i]/lab + tmp[i]/Area);
  return rp;
} // end dradp()

/**************************************************************
*
*  function: knot_thickness_0()
*  
*  purpose: calculates global radius of curvature at one vertex,
*              raised to -p power.  No factor of length in integral.
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL knot_thickness_0(struct qinfo *v_info)
{ REAL *a = pair_coord(v_info->id), *b, *c;
  REAL thick = 0.0;  /* for this vertex */
  edge_id e_id;  /* edge to create triple */

  FOR_ALL_EDGES(e_id)
  { vertex_id eh_id = get_edge_headv(e_id);
    vertex_id et_id = get_edge_tailv(e_id);
    if ( v_info->id == eh_id || v_info->id == et_id ) continue; /* incident */
    b = pair_coord(eh_id); c = pair_coord(et_id);
    thick += radp(a,b,c);
  }
  return thick;
} // end knot_thickness_0()


/**************************************************************
*
*  function: knot_thickness_0_gradient()
*  
*  purpose: gradient of knot_thickness_0
*
*/

REAL knot_thickness_0_gradient(struct qinfo *v_info)
{ REAL *a , *b, *c;
  REAL thick = 0.0;  /* thickness at this vertex */
  edge_id e_id,first_id;  /* edge to create triple */
  vertex_id v_id, w_id;

  v_id = v_info->id;
  a = pair_coord(v_id);
  FOR_ALL_EDGES(e_id)
  { vertex_id eh_id = get_edge_headv(e_id);
    vertex_id et_id = get_edge_tailv(e_id);
    if ( v_id == eh_id || v_id == et_id ) continue; /* incident */
    b = pair_coord(eh_id); c = pair_coord(et_id);
    thick += dradp(a,b,c, v_info->grad[0], 1.);
  }

  /* effect on other vertices through the edges at v */
  first_id = e_id = get_vertex_edge(v_id);
  if ( !valid_id(e_id) ) return thick;
  do
  { vertex_id v1_id = get_edge_headv(e_id);
    b = pair_coord(v1_id);
    FOR_ALL_VERTICES(w_id)
    { if ( w_id == v_id || w_id == v1_id ) continue;
      dradp(a,b,pair_coord(w_id), v_info->grad[0], 1.);
    }
    e_id = get_next_tail_edge(e_id);
  } while ( !equal_id(e_id,first_id) );
  return thick;
} // end knot_thickness_0_gradient()


/**************************************************************
*
*  function: knot_thickness()
*  
*  purpose: calculates global radius of curvature at one vertex v,
*      as min of  r(v,eh,et).
*  Because of "min", this has no gradient.
*  It should be used with  "min(vertex,thick)",  not  "total thick"
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL knot_thickness(struct qinfo *v_info)
{ REAL *a = pair_coord(v_info->id), *b, *c;
  REAL r, thick = -1.;
  edge_id e_id;  /* edge to create triple */

  FOR_ALL_EDGES(e_id)
  { vertex_id eh_id = get_edge_headv(e_id);
    vertex_id et_id = get_edge_tailv(e_id);
    if ( v_info->id == eh_id || v_info->id == et_id ) continue; /* incident */
    b = pair_coord(eh_id); c = pair_coord(et_id);
    r = rad(a,b,c);
    if (thick < 0 || r < thick) thick = r;
  }
  return thick; /* returns -1 if component only has 2 edges */
} // end knot_thickness()


/**************************************************************
*
*  function: knot_thickness2()
*  
*  purpose: calculates global radius of curvature at one vertex v,
*      as min of  r(v,w1,w2) where w1 and w2 are nbrs of some w.
*      With more than two nbrs, takes all pairs of them. With one, none.
*  Because of "min", this has no gradient.
*  It should be used with  "min(vertex,thick)",  not  "total thick"
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL knot_thickness2(struct qinfo *v_info)
{ REAL *a = pair_coord(v_info->id);
  REAL r, thick = -1.;
  vertex_id v_id,w_id,w1_id,w2_id;  /* vertex and neighbors to create triple */
  edge_id first_id,e1_id,e2_id,e_id;

  v_id = v_info->id;
  FOR_ALL_VERTICES(w_id)
  {
    first_id = get_vertex_edge(w_id);
    if ( !valid_id(first_id) ) continue;
    for ( e1_id = first_id ; ; e1_id = e2_id )
    { w1_id = get_edge_headv(e1_id);
      e2_id = get_next_tail_edge(e1_id);
      if ( equal_id(e2_id,first_id) ) break;
      if ( w1_id == v_id ) continue;
      for ( e_id = e2_id ; !equal_id(e_id,first_id) ;
                              e_id = get_next_tail_edge(e_id) )
      { w2_id = get_edge_headv(e_id);
        if ( w2_id == v_id || w2_id == w1_id ) continue;
        r = rad(a,pair_coord(w1_id),pair_coord(w2_id));
        if (thick < 0 || r < thick) thick = r;
      }
    }
  }
  return thick; /* returns -1 if there is no such w */
} // end knot_thickness2()

/**************************************************************
*
*  function: knot_local_thickness()
*  
*  purpose: calculates local radius of curvature at one vertex v,
*      as r(v1,v,v2), where v1 and v2 are nbrs of v.
*  No gradient or L^p version for now; intended for use at
*  individual vertices.
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL knot_local_thickness(struct qinfo *v_info)
{ REAL *a = pair_coord(v_info->id), *b, *c;
  edge_id e_id;  /* edge to create triple */

  e_id = get_vertex_edge(v_info->id);
  b = pair_coord(get_edge_headv(e_id));
  e_id = get_next_tail_edge(e_id);  /* assuming exactly two edges per vertex */
  c = pair_coord(get_edge_headv(e_id)); /* b and c are two nbrs of v */

  return rad(b,a,c);
} // end knot_local_thickness()


/**************************************************************
*
*  function: neighbor_pairs()
*  
*  purpose: sum of rp(v,w1,w2) over the pairs w1,w2 of neighbors of w,
*           where v is neither w nor in the pair.
*/

static REAL neighbor_pairs(
  vertex_id w_id,
  vertex_id v_id
)
{ edge_id first_id = get_vertex_edge(w_id);
  edge_id e1_id,e2_id;
  REAL sum = 0.0;

  if ( w_id == v_id || !valid_id(first_id) ) return 0.0;
  for ( e1_id = first_id ; ; e1_id = e2_id )
  { vertex_id w1_id = get_edge_headv(e1_id);
    e2_id = get_next_tail_edge(e1_id);
    if ( equal_id(e2_id,first_id) ) break;
    if ( w1_id != v_id )
    { edge_id e_id;
      for ( e_id = e2_id ; !equal_id(e_id,first_id) ;
                              e_id = get_next_tail_edge(e_id) )
      { vertex_id w2_id = get_edge_headv(e_id);
        if ( w2_id == v_id || w2_id == w1_id ) continue;
        sum += radp(pair_coord(v_id),pair_coord(w1_id),pair_coord(w2_id));
      }
    }
  }
  return sum;
} // end neighbor_pairs()

/**************************************************************
*
*  function: knot_thickness_p2()
*  
*  purpose: calculates global radius of curvature at one vertex v,
*      as Lp integral of  r(v,w1,w2).  Includes factors of length at v and w.
*      Here w1 and w2 are neighbors of vertex w. If there are more than
*      two, it has all pairs of them. If there is one, it has none.
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL knot_thickness_id(vertex_id);
REAL knot_thickness_id2(vertex_id);

REAL knot_thickness_p2(struct qinfo *v_info)
{ return knot_thickness_id2(v_info->id); }

REAL knot_thickness_id2(vertex_id v_id)
{ vertex_id w_id;
  REAL thick = 0.0;  /* for this vertex */

  FOR_ALL_VERTICES(w_id)
    thick += neighbor_pairs(w_id,v_id) * vertex_half_length(w_id);
  return thick * vertex_half_length(v_id);
} // end knot_thickness_id2()


/**************************************************************
*
*  function: knot_thickness_p2_gradient()
*  
*  purpose: calculates gradient of global radius of curvature at one vertex v,
*      as Lp integral of  r(v,w1,w2).  Includes factors of length at v and w.
*      Here w1 and w2 are neighbors of vertex w, as in knot_thickness_p2.
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL knot_thickness_p2_gradient(struct qinfo *v_info)
{ vertex_id v_id = v_info->id;
  REAL *a = pair_coord(v_id), *c;
  REAL temp[MAXCOORD], side[MAXCOORD];
  REAL len, lv, l1;
  REAL thick = 0.0;  /* for this vertex */
  REAL dlv;  /* derivative of total energy by l(v) */
  vertex_id v1_id,v2_id, w_id;  /* neighbors */
  edge_id first_id, e_id, e1_id, e2_id, back_id;
  int i;

  first_id = get_vertex_edge(v_id);
  if ( !valid_id(first_id) ) return 0.0; /* has no length */
  lv = vertex_half_length(v_id);

  /* v itself, with pairs of neighbors of all w */
  for ( i = 0 ; i < SDIM ; i++ ) temp[i] = 0.0;
  FOR_ALL_VERTICES(w_id)
  { edge_id w_first = get_vertex_edge(w_id);
    REAL lw;

    if ( w_id == v_id || !valid_id(w_first) ) continue;
    lw = vertex_half_length(w_id);
    for ( e1_id = w_first ; ; e1_id = e2_id )
    { v1_id = get_edge_headv(e1_id);
      e2_id = get_next_tail_edge(e1_id);
      if ( equal_id(e2_id,w_first) ) break;
      if ( v1_id == v_id ) continue;
      for ( e_id = e2_id ; !equal_id(e_id,w_first) ;
                              e_id = get_next_tail_edge(e_id) )
      { v2_id = get_edge_headv(e_id);
        if ( v2_id == v_id || v2_id == v1_id ) continue;
        thick += dradp(a,pair_coord(v1_id),pair_coord(v2_id),temp,lw);
      }
    }
  }     /* now temp is sum_w l(w)*d_v(rp(v,w1,w2)) */
  for ( i = 0 ; i < SDIM ; i++ )
    v_info->grad[0][i] += temp[i]*lv;

  /* v in the place of w, where only its length matters */
  dlv = thick;
  FOR_ALL_VERTICES(w_id)
    dlv += neighbor_pairs(v_id,w_id) * vertex_half_length(w_id);

  /* neighbors of v */
  e1_id = first_id;
  do
  { REAL dl1; /* derivative of total energy by l(v1) */

    v1_id = get_edge_headv(e1_id);
    l1 = vertex_half_length(v1_id);
    dl1 = knot_thickness_id2(v1_id)/l1;
    FOR_ALL_VERTICES(w_id)
      dl1 += neighbor_pairs(v1_id,w_id) * vertex_half_length(w_id);

    /* v as neighbor of v1, in pairs with other neighbors of v1 */
    back_id = inverse_id(e1_id);
    for ( e2_id = get_next_tail_edge(back_id) ; !equal_id(e2_id,back_id) ;
                               e2_id = get_next_tail_edge(e2_id) )
    { v2_id = get_edge_headv(e2_id);
      if ( v2_id == v_id ) continue;
      c = pair_coord(v2_id);
      FOR_ALL_VERTICES(w_id)
      { if ( w_id == v_id || w_id == v1_id || w_id == v2_id ) continue;
        dradp(a,c,pair_coord(w_id),v_info->grad[0],
                        l1*vertex_half_length(w_id));
      }
    }

    /* length of the edge, half in l(v) and half in l(v1) */
    get_edge_side(e1_id,side);
    len = get_edge_length(e1_id);
    for ( i = 0 ; i < SDIM ; i++ )
      v_info->grad[0][i] -= (dlv + dl1)/2*side[i]/len; /* points away from v */
    e1_id = get_next_tail_edge(e1_id);
  } while ( !equal_id(e1_id,first_id) );

  return thick*lv;
} // end knot_thickness_p2_gradient()


/**************************************************************
*
*  function: knot_thickness_p()
*  
*  purpose: calculates global radius of curvature at one vertex v,
*      as Lp integral of  r(v,w,w).  Includes factors of length at v and w.
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL knot_thickness_id(vertex_id);

REAL knot_thickness_p(struct qinfo *v_info)
{ return knot_thickness_id(v_info->id); }

REAL knot_thickness_id(vertex_id v_id)
{ REAL *a = pair_coord(v_id), *b, *c;
  REAL thick = 0.0;  /* for this vertex */
  edge_id e_id;  /* edge to create triple */

  FOR_ALL_EDGES(e_id)
  { vertex_id eh_id = get_edge_headv(e_id);
    vertex_id et_id = get_edge_tailv(e_id);
    if ( v_id == eh_id || v_id == et_id ) continue; /* incident */
    b = pair_coord(eh_id); c = pair_coord(et_id);
    thick += radp(a,b,c) * get_edge_length(e_id);
  }
  return thick * vertex_half_length(v_id); /* this is rp(v,eh,et)*l(e)*l(v) */
} // end knot_thickness_id()


/**************************************************************
*
*  function: knot_thickness_p_gradient()
*  
*  purpose: gradient of knot_thickness_p
*
*/

REAL knot_thickness_p_gradient(struct qinfo *v_info)
{ REAL *a , *b, *c, *d;
  REAL temp[MAXCOORD], side[MAXCOORD], len;
  REAL thick = 0.0;  /* thickness at this vertex */
  REAL lv;  /* half length of star of this vertex */
  edge_id e_id,first_id;  /* edge to create triple */
  vertex_id v_id, w_id;  /* vertex to create triple */
  int i;

  v_id = v_info->id;
  first_id = get_vertex_edge(v_id);
  if ( !valid_id(first_id) ) return 0.0; /* has no length */
  a = pair_coord(v_id);
  lv = vertex_half_length(v_id);

  for ( i = 0 ; i < SDIM ; i++ ) temp[i] = 0.;
  FOR_ALL_EDGES(e_id)
  { vertex_id eh_id = get_edge_headv(e_id);
    vertex_id et_id = get_edge_tailv(e_id);
    if ( v_id == eh_id || v_id == et_id ) continue; /* incident */
    b = pair_coord(eh_id); c = pair_coord(et_id);
    thick += dradp(a,b,c,temp, get_edge_length(e_id));
  }     /* now temp is sum_e l(e)*d_v(rp(v,eh,et)) */
  for ( i = 0 ; i < SDIM ; i++ )
    v_info->grad[0][i] += temp[i]*lv;

  e_id = first_id;
  do
  { vertex_id v1_id = get_edge_headv(e_id);
    REAL dlen; /* derivative of total energy by length of this edge */

    b = pair_coord(v1_id);
    get_edge_side(e_id,side);
    len = get_edge_length(e_id);

    /* length of the edge as part of l(v) and l(v1) */
    dlen = (thick + knot_thickness_id(v1_id)/vertex_half_length(v1_id))/2;

    /* the edge in thickness of all other vertices */
    FOR_ALL_VERTICES(w_id)
    { REAL lw;
      if ( w_id == v_id || w_id == v1_id ) continue;
      d = pair_coord(w_id);
      lw = vertex_half_length(w_id);
      dradp(a,b,d, v_info->grad[0], len*lw);
      dlen += radp(a,b,d)*lw;
    }
    for ( i = 0 ; i < SDIM ; i++ )
      v_info->grad[0][i] -= dlen*side[i]/len; /* side points away from v */
    e_id = get_next_tail_edge(e_id);
  } while ( !equal_id(e_id,first_id) );

  return thick*lv;
} // end knot_thickness_p_gradient()


/**************************************************************
*
*  function: knot_energy()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others.
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL knot_energy(struct qinfo *v_info)
{ REAL *x = pair_coord(v_info->id);
  REAL energy = 0.0;  /* for this vertex */
  vertex_id v_id;  /* other vertex */
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL rr,p;
  REAL vcharge = charge_attr >= 0 ? 
        *((REAL*)get_extra(v_info->id,charge_attr)) : 1.;

  FOR_ALL_VERTICES(v_id)
  { REAL *y = pair_coord(v_id);
    REAL charges;
    if ( v_id <= v_info->id ) continue; /* each pair once */
    charges = charge_attr >= 0 ? 
                  *((REAL*)get_extra(v_id,charge_attr))*vcharge : 1.;
    for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
    rr = SDIM_dot(d,d);
    ke_pow(rr,p);
    energy += charges/p;  /* inverse power potential */
  }
  return 2*energy; /* since each pair once */
} // end knot_energy()



/**************************************************************
*
*  function: knot_energy_gradient()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL knot_energy_gradient(struct qinfo *v_info)
{ REAL *x = pair_coord(v_info->id);
  REAL energy = 0.0;  /* for this vertex */
  vertex_id v_id;
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL rr,p,fact;
  REAL vcharge = charge_attr >= 0 ? 
        *((REAL*)get_extra(v_info->id,charge_attr)) : 1.;

  FOR_ALL_VERTICES(v_id)
  { REAL *y = pair_coord(v_id);
    REAL charges;
    if ( equal_id(v_info->id,v_id) ) continue;
    charges = charge_attr >= 0 ? 
              *((REAL*)get_extra(v_id,charge_attr))*vcharge : 1.;
    for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
    rr = SDIM_dot(d,d);
    ke_pow(rr,p);
    energy += charges/p;
    fact = 2*ke_power/(p*rr);
    for ( i = 0 ; i < SDIM ; i++ ) 
      v_info->grad[0][i] -= 2*charges*fact*d[i];
  }
  return energy;
} // end knot_energy_gradient()

/*******************************************************
*
*     function: knot_energy_hessian()
*
*     purpose: calculate knot energy hessian
*/

REAL knot_energy_hessian(struct qinfo *v_info)
{
  REAL *x = pair_coord(v_info->id);
  REAL energy = 0.0;  /* for this vertex */
  vertex_id w_id;
  int i,j;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL rr,p,fact;
  MAT2D(hessvw,MAXCOORD,MAXCOORD);
  MAT2D(hessvv,MAXCOORD,MAXCOORD);
  REAL modulus;
  REAL vcharge = charge_attr >= 0 ? 
        *((REAL*)get_extra(v_info->id,charge_attr)) : 1.;

  modulus = METH_INSTANCE(v_info->method)->modulus
                  *GEN_QUANT(METH_INSTANCE(v_info->method)->quants[0])->modulus;
  /* need modulus due to direct insertion into hessian */

  for(i=0;i<SDIM;i++) for(j=0;j<SDIM;j++) hessvv[i][j]=0.;

  FOR_ALL_VERTICES(w_id)
  { REAL *y = pair_coord(w_id);
    REAL charges;
    if ( equal_id(v_info->id,w_id) ) continue;
    charges = charge_attr >= 0 ? 
              *((REAL*)get_extra(w_id,charge_attr))*vcharge : 1.;
    for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
    rr = SDIM_dot(d,d);
    ke_pow(rr,p);
    energy += charges/p;
    fact = 2*ke_power/(p*rr);
    for ( i = 0 ; i < SDIM ; i++ ) 
      v_info->grad[0][i] -= 2*charges*fact*d[i];
    for ( i=0; i<SDIM; i++ )
      for ( j=0; j<SDIM; j++ )
      {
        register REAL hessij = fact*((2*ke_power+2)/rr * d[i]*d[j] - (i==j));
        hessij *= modulus*charges;
        hessvw[i][j] = - hessij;
        hessvv[i][j] += 2*hessij;
      }
    fill_mixed_entry(v_info->S, v_info->id, w_id, hessvw);
  }
  fill_self_entry(v_info->S, v_info->id, hessvv);
  return modulus*energy;
} // end knot_energy_hessian()

/********************************************************************/
/*  This set of routines is for the gradient^2 of the last energy */
/*  assuming the points are constrained to the unit sphere */

static REAL *charge_grads = NULL;
static int cg_nverts = 0;

/***************************************************************
*
*  function: charge_gradient_init()
*
*  purpose: initialization for charge_gradient() and 
*              charge_gradient_gradient().
*/
void charge_gradient_init(
  int mode, /* energy or gradient */
  struct method_instance *mi
)
{
    vertex_id u_id,v_id;  /* two vertices */
    int nv;

    knot_power_init(mode,mi);

    if ((nv = web.skel[VERTEX].max_ord+1) != cg_nverts)
    {
         if (charge_grads) list_free((char*)charge_grads,ETERNAL_BLOCK);
         charge_grads = (REAL*)my_list_calloc(nv, MAXCOORD*sizeof(REAL),ETERNAL_BLOCK);
         cg_nverts = nv;
     }

    FOR_ALL_VERTICES(u_id)
    {
      int i;
      REAL *x = pair_coord(u_id);
      REAL *w = charge_grads+MAXCOORD*ordinal(u_id);

      for ( i = 0 ; i < SDIM ; i++ ) w[i] = 0.;
      FOR_ALL_VERTICES(v_id)
      {
          REAL *y = pair_coord(v_id);
          REAL d[MAXCOORD];         /* difference vector */
          REAL rr;

          if (u_id==v_id) continue;
          for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
          rr = SDIM_dot(d,d);
          for ( i = 0 ; i < SDIM ; i++ ) w[i] -= d[i]/pow(rr,(2*ke_power+2)/2);
      }
   }
} // end charge_gradient_init()

/**************************************************************
*
*  function: charge_gradient()
*  
*  purpose: calculates force^2 on one vertex from charges at all others
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL charge_gradient(struct qinfo *v_info)
{
  REAL *x = pair_coord(v_info->id);
  REAL *w = charge_grads+MAXCOORD*ordinal(v_info->id);
  REAL wx = SDIM_dot(w,x);
  return SDIM_dot(w,w) - wx*wx;
} // end charge_gradient()


/**************************************************************
*
*  function: charge_gradient_gradient()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL charge_gradient_gradient(struct qinfo *v_info)
{ REAL *xi = pair_coord(v_info->id);
  vertex_id v_id;
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL *wi,*wj; /* force vectors at vertices */
  REAL yi[MAXCOORD], yd[MAXCOORD]; /* more forces */
  REAL rr,p,ddd;

  wi = charge_grads+MAXCOORD*ordinal(v_info->id);
  ddd = SDIM_dot(wi,xi);
  for ( i = 0 ; i < SDIM ; i++ ) 
      v_info->grad[0][i] = -2*ddd*wi[i]; /* diagonal term in gradient */
  for ( i = 0 ; i < SDIM ; i++ )  yi[i] = wi[i] - ddd*xi[i];
  FOR_ALL_VERTICES(v_id)
  { REAL *xj = pair_coord(v_id);
    if ( equal_id(v_info->id,v_id) ) continue;
    for ( i = 0 ; i < SDIM ; i++ ) d[i] = xi[i] - xj[i];
    rr = SDIM_dot(d,d);
    wj = charge_grads+MAXCOORD*ordinal(v_id);
    ddd = SDIM_dot(wj,xj);
    for ( i = 0 ; i < SDIM ; i++ ) yd[i] = yi[i] - wj[i] + ddd*xj[i];
    ddd = SDIM_dot(yd,d);
    p = pow(rr,(2*ke_power+2)/2);  /* power of distance */
    for ( i = 0 ; i < SDIM ; i++ )
      v_info->grad[0][i] += (-2*yd[i] + 2*(2*ke_power+2)*ddd*d[i]/rr)/p;
  }
  return SDIM_dot(yi,yi);
} // end charge_gradient_gradient()

/* Next set of routines is for uniform charge distribution */

/***************************************************************
*
*  function: uniform_knot_energy_init()
*
*  purpose: initialization for knot_energy() and 
*              knot_energy_gradient() and knot_thickness_p().
*/

void uniform_knot_energy_init(
int mode, /* energy or gradient */
struct method_instance *mi
)
{
  edge_id e_id;
  vertex_id v_id;

  knot_power_init(mode,mi);

  FOR_ALL_VERTICES(v_id)
  {
     get_vertex_evalence(v_id);
  }
  FOR_ALL_EDGES(e_id)
  {
     calc_edge(e_id);
  }
} // end uniform_knot_energy_init()

/**************************************************************
*
*  function: uniform_knot_energy()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others. Charge at vertex is half the length of 
*              star, so total charge is the length of the curve.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL uniform_knot_energy(struct qinfo *v_info)
{ REAL *x = pair_coord(v_info->id);
  REAL energy = 0.0;  /* for this vertex */
  vertex_id v_id;  /* other vertex */
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL rr;
  REAL ti;  /* length weights of vertices, ti for home vertex */
  REAL p;

  ti = vertex_half_length(v_info->id);
  FOR_ALL_VERTICES(v_id)
  { REAL *y = pair_coord(v_id);
    if ( v_id <= v_info->id ) continue; /* each pair once */
      for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
    rr = SDIM_dot(d,d);
    ke_pow(rr,p);
    energy += ti*vertex_half_length(v_id)/p;
  }
  return 2*energy; /* since each pair once */
} // end uniform_knot_energy()


/**************************************************************
*
*  function: uniform_potential()
*  
*  purpose: calculates potential at a vertex due to uniform charge
*              on all others, optionally with gradient.
*/

static REAL uniform_potential(
  vertex_id v_id,
  REAL *grad  /* for return; NULL if not wanted */
)
{ REAL *x = pair_coord(v_id);
  vertex_id w_id;
  REAL sum = 0.0;
  int i;

  if ( grad ) 
    for ( i = 0 ; i < SDIM ; i++ ) grad[i] = 0.0;
  FOR_ALL_VERTICES(w_id)
  { REAL *y = pair_coord(w_id);
    REAL d[MAXCOORD]; /* difference vector between vertices */
    REAL rr,p,term;

    if ( equal_id(v_id,w_id) ) continue;
    for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
    rr = SDIM_dot(d,d);
    ke_pow(rr,p);
    term = vertex_half_length(w_id)/p;
    sum += term;
    if ( grad )
      for ( i = 0 ; i < SDIM ; i++ ) grad[i] -= 2*ke_power*term*d[i]/rr;
  }
  return sum;
} // end uniform_potential()

/**************************************************************
*
*  function: uniform_knot_energy_gradient()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others. Any number of edges per vertex.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL uniform_knot_energy_gradient(struct qinfo *v_info)
{ int i;
  REAL ti = vertex_half_length(v_info->id); 
  REAL sum; /* potential at home vertex */
  REAL grad[MAXCOORD];
  edge_id e_id,first_e;

  sum = uniform_potential(v_info->id,grad);

  /* change of distances; twice since each pair counts in both orders */
  for ( i = 0 ; i < SDIM ; i++ ) 
    v_info->grad[0][i] = 2*ti*grad[i];

  /* change of lengths, which are shared equally by the ends of an edge */
  e_id = first_e = get_vertex_edge(v_info->id);
  if ( valid_id(e_id) )
  do
  { REAL side[MAXCOORD];  /* edge vector away from home vertex */
    REAL len;
    vertex_id w_id = get_edge_headv(e_id);

    get_edge_side(e_id,side);
    len = sqrt(SDIM_dot(side,side));
    if ( (len > 0.0) && !equal_id(w_id,v_info->id) )
    { REAL fact = (sum + uniform_potential(w_id,NULL))/len;
      for ( i = 0 ; i < SDIM ; i++ )
        v_info->grad[0][i] -= fact*side[i];
    }
    e_id = get_next_tail_edge(e_id);
  } while ( !equal_id(e_id,first_e) );

  return ti*sum;
} // end uniform_knot_energy_gradient()

/******************************************************************
*
*  function: uniform_normalization()
*
*  purpose: calculates internal knot energy to normalize
*              singular divergence of integral.
*/

REAL uniform_normalization(struct qinfo *v_info)
{
  vertex_id v_id;
  edge_id e_id,ee_id;
  REAL ti,tj;
  REAL dist=0.,energy=0.;
  REAL power;

  e_id = get_vertex_edge(v_info->id);
  if ( !valid_id(e_id) ) return 0.0;
  ti = get_edge_length(e_id);
  ee_id = get_next_tail_edge(e_id); /* assuming exactly two edges per vertex */
  ti = (ti + get_edge_length(ee_id))/2;

  power = globals(exponent_param)->value.real;
  for ( v_id = get_edge_headv(e_id) ; v_id != v_info->id ;
             e_id = ee_id, v_id = get_edge_headv(e_id) )
  {
    dist += (tj = get_edge_length(e_id));
    ee_id = inverse_id(get_next_head_edge(e_id));
    tj = (tj + get_edge_length(ee_id))/2;
    energy += ti*tj/pow(dist,power);
  }
  return 2*energy;
} // end uniform_normalization()

/******************************************************************
*
*  function: uniform_binormalization()
*
*  purpose: calculates internal knot energy to normalize
*              singular divergence of integral.  Uses shorter distance.
*/

REAL uniform_binormalization(struct qinfo *v_info)
{
  vertex_id v_id;
  edge_id e_id,ee_id;
  REAL ti,tj;
  REAL dist=0.,energy=0.,comp_len;
  REAL power;

  e_id = get_vertex_edge(v_info->id);
  if ( !valid_id(e_id) ) return 0.0;
  comp_len = ti = get_edge_length(e_id);
  ee_id = get_next_tail_edge(e_id); /* assuming exactly two edges per vertex */
  ti = (ti + get_edge_length(ee_id))/2;

  power = globals(exponent_param)->value.real;
  for ( ee_id = inverse_id(get_next_head_edge(e_id)); ee_id != e_id;
          ee_id = inverse_id(get_next_head_edge(ee_id)) )
     comp_len += get_edge_length(ee_id);
  for ( v_id = get_edge_headv(e_id) ; v_id != v_info->id ;
             e_id = ee_id, v_id = get_edge_headv(e_id) )
  {
    dist += (tj = get_edge_length(e_id));
    ee_id = inverse_id(get_next_head_edge(e_id));
    tj = (tj + get_edge_length(ee_id))/2;
    energy += ti*tj/pow((2*dist<comp_len? dist : comp_len-dist), power);
  }
  return energy;
} // end uniform_binormalization()

/**************************************************************
*
*  function: vertex_area_share()
*
*  purpose: surface area belonging to a vertex, which is a third of the 
*           facets around it. get_vertex_area_star() has all of them.
*           Facets of the simplex model have web.dimension+1 vertices.
*/

#define FACET_SHARES (web.representation == SIMPLEX ? web.dimension+1 : 3)

static REAL vertex_area_share(vertex_id v_id)
{ return get_vertex_area_star(v_id)/FACET_SHARES;
} // end vertex_area_share()

/**************************************************************
*
*  function: add_simplex_share_gradient()
*
*  purpose: add_area_share_gradient() for the simplex model, whose 
*           facets are lists of vertices without edges, in any dimension.
*/

static void add_simplex_share_gradient(
  vertex_id v_id,
  REAL *sums,  /* potentials of vertices, by ordinal */
  REAL *grad   /* to add to */
)
{ facet_id f_id,first_f;

  f_id = first_f = get_vertex_first_facet(v_id);
  if ( !valid_id(f_id) ) return;
  do
  { vertex_id *v = get_facet_vertices(f_id);
    REAL *x = get_coord(v_id);
    REAL side[MAXCOORD][MAXCOORD]; /* from vertex to the others */
    REAL matspace[MAXCOORD][MAXCOORD];
    REAL *mat[MAXCOORD];
    REAL det,sum = 0.0;
    int i,j,k,n = 0;

    for ( k = 0 ; k <= web.dimension ; k++ )
    { REAL *y = get_coord(v[k]);
      sum += sums[ordinal(v[k])];
      if ( equal_id(v[k],v_id) || (n >= web.dimension) ) continue;
      for ( j = 0 ; j < SDIM ; j++ )
        side[n][j] = y[j] - x[j];
      n++;
    }
    for ( k = 0 ; k < web.dimension ; k++ )
    { mat[k] = matspace[k];
      for ( j = 0 ; j <= k ; j++ )
        mat[j][k] = mat[k][j] = SDIM_dot(side[j],side[k]);
    }
    det = det_adjoint(mat,web.dimension); /* area is sqrt(det)/n! */
    if ( det > 0.0 )
    { REAL fact = 2*sum/FACET_SHARES/web.simplex_factorial/sqrt(det);
      for ( k = 0 ; k < web.dimension ; k++ )
        for ( i = 0 ; i < web.dimension ; i++ )
          for ( j = 0 ; j < SDIM ; j++ )
            grad[j] -= fact*mat[k][i]*side[i][j];
    }
    f_id = get_next_vertex_facet(v_id,f_id);
  } while ( !equal_element(f_id,first_f) );
} // end add_simplex_share_gradient()

/**************************************************************
*
*  function: add_area_share_gradient()
*
*  purpose: For an energy that is the sum over vertices of area share times 
*           a potential due to the area shares of the others, adds the 
*           gradient due to the change of areas when a vertex moves.
*           Visits each facet around the vertex once, also at borders 
*           and branches of the surface.
*/

static void add_area_share_gradient(
  vertex_id v_id,
  REAL *sums,  /* potentials of vertices, by ordinal */
  REAL *grad   /* to add to */
)
{ facetedge_id fe,first_fe;
  
  if ( web.representation == SIMPLEX )
  { add_simplex_share_gradient(v_id,sums,grad);
    return;
  }
  if ( web.representation != SOAPFILM ) return;
  fe = first_fe = get_vertex_first_facet(v_id);
  if ( !valid_id(fe) ) return;
  do
  { REAL side1[MAXCOORD],side2[MAXCOORD]; /* from vertex, and opposite */
    REAL s11,s12,s22,area,sum;
    facetedge_id next_fe = get_next_edge(fe);
    int i;

    get_edge_side(get_fe_edge(fe),side1);
    get_edge_side(get_fe_edge(next_fe),side2);
    s11 = SDIM_dot(side1,side1);
    s12 = SDIM_dot(side1,side2);
    s22 = SDIM_dot(side2,side2);
    area = sqrt(s11*s22 - s12*s12);  /* of parallelogram */
    sum = sums[ordinal(v_id)] + sums[ordinal(get_fe_headv(fe))]
                              + sums[ordinal(get_fe_headv(next_fe))];
    if ( area > 0.0 )
      for ( i = 0 ; i < SDIM ; i++ )
        grad[i] += 2*sum*(s12*side2[i] - s22*side1[i])/area/6;
    fe = get_next_vertex_facet(v_id,fe);
  } while ( !equal_element(fe,first_fe) );
} // end add_area_share_gradient()

/***************************************************************
*
*  function: facet_knot_energy_init()
*
*  purpose: initialization for knot_energy() and 
*              knot_energy_gradient().
*/

#define SURF_KNOTPOW_NAME "surface_knot_power"

void facet_knot_energy_init(
  int mode, /* energy or gradient */
  struct method_instance *mi
)
{
  (void)mode; (void)mi;
  REAL *x;
  vertex_id v_id,vv_id; 
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL rr;
  REAL power;
  REAL tj;  

  if ( threadflag )
  { /* get facet areas up to date, since many threads will use each */
    FOR_ALL_VERTICES(v_id)
      get_vertex_area_star(v_id);
  }

   exponent_param = lookup_global(SURF_KNOTPOW_NAME);
  if ( exponent_param < 0 ) /* missing, so add */
  { exponent_param = add_global(SURF_KNOTPOW_NAME);
    globals(exponent_param)->value.real = 4.0;  /* default */
    globals(exponent_param)->flags |=  ORDINARY_PARAM | RECALC_PARAMETER | ALWAYS_RECALC;
  }
    
  power = globals(exponent_param)->value.real;

  /* basic sums */
  if ( f_sums ) myfree((char*)f_sums);
  f_sums = (REAL *)mycalloc(web.skel[VERTEX].max_ord+1,sizeof(REAL));

  FOR_ALL_VERTICES(v_id)
  { int ordv = ordinal(v_id);
     REAL val;
     REAL ti = vertex_area_share(v_id);
     x = pair_coord(v_id);
     FOR_ALL_VERTICES(vv_id)
     { REAL *y = pair_coord(vv_id);
        int ordvv = ordinal(vv_id);
        if ( ordvv <= ordv ) continue;
        tj = vertex_area_share(vv_id);
        for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
        rr = SDIM_dot(d,d);
        val = pow(rr,power/2);  /* inverse power potential */
        f_sums[ordv] += tj/val;
        f_sums[ordvv] += ti/val;
     }
  }
} // end facet_knot_energy_init()

/**************************************************************
*
*  function: facet_knot_energy()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others. Charge at vertex is its share of area.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL facet_knot_energy(struct qinfo *v_info)
{ REAL ti,energy;

  ti = vertex_area_share(v_info->id);
  energy = ti*f_sums[ordinal(v_info->id)];
  return energy; /* because pair counts in both orders */
} // end facet_knot_energy()


/**************************************************************
*
*  function: facet_knot_energy_gradient()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others.
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL facet_knot_energy_gradient(struct qinfo *v_info)
{ REAL *x = pair_coord(v_info->id);
  vertex_id v_id;
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL rr,p;
  REAL power,halfpower;
  REAL ti,tj;  /* area weights of vertices, ti for home vertex */
  REAL sum[MAXCOORD];

  ti = vertex_area_share(v_info->id);
  power = globals(exponent_param)->value.real;
  halfpower = power/2;
  for ( i = 0 ; i < SDIM ; i++ ) 
    v_info->grad[0][i] = 0.0; /* intialize gradient */

  /* distant change part */
  for ( i = 0 ; i < SDIM ; i++ ) sum[i] = 0.0;
  FOR_ALL_VERTICES(v_id)
  { REAL *y = pair_coord(v_id);

    tj = vertex_area_share(v_id);
    for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
    rr = SDIM_dot(d,d);
    if ( !equal_id(v_id,v_info->id) ) /* don't do self */
     { p = power*tj/rr/pow(rr,halfpower);  /* inverse power potential */
       for ( i = 0 ; i < SDIM ; i++ ) 
          sum[i] -= p*d[i];
     }
  }
  for ( i = 0 ; i < SDIM ; i++ )
      v_info->grad[0][i] += 2*ti*sum[i];
 
  /* area change part; twice since each pair counts in both orders */
  add_area_share_gradient(v_info->id,f_sums,v_info->grad[0]);

  return ti*f_sums[ordinal(v_info->id)];
} // end facet_knot_energy_gradient()

/**************************************************************************/
/**************************************************************************/

/****************************************************************************
*
* function: facet_knot_energy_fix()
*
* purpose: provide adjacent vertex correction to facet_knot_energy
*
*/

static REAL *fix_sums;  /* for sums to adjacent vertices */

/* Adjacent vertices in the simplex model: those of the vertex of ordinal n
   are simplex_nbrs[simplex_nbr_start[n]] to simplex_nbrs[simplex_nbr_end[n]-1] */
static int *simplex_nbr_start, *simplex_nbr_end;
static vertex_id *simplex_nbrs;

/***************************************************************
*
*  function: find_simplex_neighbors()
*
*  purpose: list the vertices that share a facet with each vertex, once 
*           each. Edges can't be used for this in the simplex model, since 
*           they need not all be listed, and may have more than two vertices.
*/

static void find_simplex_neighbors(void)
{ int count = web.skel[VERTEX].max_ord+1;
  int *seen = (int*)temp_calloc(count,sizeof(int)); /* 1 + last one listed for */
  int max = 0, n = 0, k;
  facet_id f_id;
  vertex_id v_id;

  FOR_ALL_FACETS(f_id) 
    max += web.dimension*(web.dimension+1);
  if ( simplex_nbr_start ) myfree((char*)simplex_nbr_start);
  if ( simplex_nbr_end ) myfree((char*)simplex_nbr_end);
  if ( simplex_nbrs ) myfree((char*)simplex_nbrs);
  simplex_nbr_start = (int*)mycalloc(count,sizeof(int));
  simplex_nbr_end = (int*)mycalloc(count,sizeof(int));
  simplex_nbrs = (vertex_id*)mycalloc(max+1,sizeof(vertex_id));

  FOR_ALL_VERTICES(v_id)
  { int ord = ordinal(v_id);
    facet_id first_f;

    simplex_nbr_start[ord] = simplex_nbr_end[ord] = n;
    f_id = first_f = get_vertex_first_facet(v_id);
    if ( !valid_id(f_id) ) continue;
    seen[ord] = ord+1;  /* not its own neighbor */
    do
    { vertex_id *v = get_facet_vertices(f_id);
      for ( k = 0 ; k <= web.dimension ; k++ )
        if ( seen[ordinal(v[k])] != ord+1 )
        { seen[ordinal(v[k])] = ord+1;
          simplex_nbrs[n++] = v[k];
        }
      f_id = get_next_vertex_facet(v_id,f_id);
    } while ( !equal_element(f_id,first_f) );
    simplex_nbr_end[ord] = n;
  }
  temp_free((char*)seen);
} // end find_simplex_neighbors()

/***************************************************************
*
*  function: facet_knot_energy_fix_init()
*
*/

void facet_knot_energy_fix_init(
  int mode, /* energy or gradient */
  struct method_instance *mi
)
{
  (void)mode; (void)mi;
  edge_id e_id;
  REAL *x;
  vertex_id v_id,vv_id; 
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL rr;
  REAL power;

  if ( threadflag )
  { /* make facet lists of vertices now, since many threads will use them */
    FOR_ALL_VERTICES(v_id)
      get_vertex_area_star(v_id);
  }

  exponent_param = lookup_global(SURF_KNOTPOW_NAME);
  if ( exponent_param < 0 ) /* missing, so add */
   { exponent_param = add_global(SURF_KNOTPOW_NAME);
     globals(exponent_param)->value.real = 4.0;  /* default */
     globals(exponent_param)->flags |=  ORDINARY_PARAM | RECALC_PARAMETER | ALWAYS_RECALC;
   }
    
  /* get basic sums */
  power = globals(exponent_param)->value.real/2; /* since rr already square */
  if ( fix_sums ) myfree((char*)fix_sums);
  fix_sums = (REAL *)mycalloc(web.skel[VERTEX].max_ord+1,sizeof(REAL));
  if ( web.representation == SIMPLEX )
  { find_simplex_neighbors();
    FOR_ALL_VERTICES(v_id)
    { int ordv = ordinal(v_id);
      int n;
      x = pair_coord(v_id);
      for ( n = simplex_nbr_start[ordv] ; n < simplex_nbr_end[ordv] ; n++ )
      { REAL *y = pair_coord(simplex_nbrs[n]);
        for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
        rr = SDIM_dot(d,d);
        fix_sums[ordv] += vertex_area_share(simplex_nbrs[n])/pow(rr,power);
      }
    }
  }
  else
  FOR_ALL_EDGES(e_id)
  { 
     REAL val;
     int ordv;
     REAL *y;
     REAL ti,tj;
     int ordvv;
     v_id = get_edge_tailv(e_id);
     vv_id = get_edge_headv(e_id);
     ordv = ordinal(v_id);
     ordvv = ordinal(vv_id);
     x = pair_coord(v_id);
     y = pair_coord(vv_id);
     ti = vertex_area_share(v_id);
     tj = vertex_area_share(vv_id);
     for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
     rr = SDIM_dot(d,d);
     val = pow(rr,power);  /* inverse power potential */
     fix_sums[ordv] += tj/val;
     fix_sums[ordvv] += ti/val;
  }
} // end facet_knot_energy_fix_init()

/**************************************************************
*
*  function: facet_knot_energy_fix()
*  
*  purpose: calculates energy of one vertex due to potential
*              with its neighbors. Charge at vertex is its share of area.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL facet_knot_energy_fix(struct qinfo *v_info)
{ REAL ti,energy;

  ti = vertex_area_share(v_info->id);
  energy = ti*fix_sums[ordinal(v_info->id)];
  return energy;
} // end facet_knot_energy_fix()


/**************************************************************
*
*  function: add_fix_pair_gradient()
*
*  purpose: adds the change of the potential of one vertex due to a 
*           neighbor when the vertex moves, without its area share.
*/

static void add_fix_pair_gradient(
  REAL *x,          /* coordinates of home vertex */
  vertex_id v_id,   /* neighbor */
  REAL *sum         /* to add to */
)
{ REAL *y = pair_coord(v_id);
  REAL power = globals(exponent_param)->value.real;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL rr,p;
  int i;

  for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
  rr = SDIM_dot(d,d);
  p = power*vertex_area_share(v_id)/rr/pow(rr,power/2);
  for ( i = 0 ; i < SDIM ; i++ ) 
    sum[i] -= p*d[i];
} // end add_fix_pair_gradient()

/**************************************************************
*
*  function: facet_knot_energy_fix_gradient()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL facet_knot_energy_fix_gradient(struct qinfo *v_info)
{ REAL *x = pair_coord(v_info->id);
  int i;
  REAL ti;  /* area weight of home vertex */
  edge_id e_id,first_e;
  REAL sum[MAXCOORD];

  ti = vertex_area_share(v_info->id);
  for ( i = 0 ; i < SDIM ; i++ ) 
    v_info->grad[0][i] = 0.0; /* intialize gradient */

  /* distant change part */
  for ( i = 0 ; i < SDIM ; i++ ) sum[i] = 0.0;
  /* go around all neighbor vertices */
  if ( web.representation == SIMPLEX )
  { int ord = ordinal(v_info->id);
    int n;
    for ( n = simplex_nbr_start[ord] ; n < simplex_nbr_end[ord] ; n++ )
      add_fix_pair_gradient(x,simplex_nbrs[n],sum);
  }
  else if ( valid_id(e_id = first_e = get_vertex_edge(v_info->id)) )
  do
  { add_fix_pair_gradient(x,get_edge_headv(e_id),sum);
    e_id = get_next_tail_edge(e_id);
  } while ( !equal_id(e_id,first_e) );
  for ( i = 0 ; i < SDIM ; i++ )
      v_info->grad[0][i] += 2*ti*sum[i];
 
  /* area change part; twice since each pair counts in both orders */
  add_area_share_gradient(v_info->id,fix_sums,v_info->grad[0]);

  return ti*fix_sums[ordinal(v_info->id)];
} // end facet_knot_energy_fix_gradient()

/**************************************************************************/
/**************************************************************************/

/***************************************************************
*
*  function: xfacet_knot_energy_init()
*
*  purpose: initialization for knot_energy() and 
*              knot_energy_gradient().
*  Does not do fsums in attempt to be more efficient with MPI
*/

void xfacet_knot_energy_init(
  int mode, /* energy or gradient */
  struct method_instance *mi
)
{
  (void)mode; (void)mi;
  exponent_param = lookup_global(SURF_KNOTPOW_NAME);
  if ( exponent_param < 0 ) /* missing, so add */
  { exponent_param = add_global(SURF_KNOTPOW_NAME);
    globals(exponent_param)->value.real = 4.0;  /* default */
    globals(exponent_param)->flags |=  ORDINARY_PARAM | RECALC_PARAMETER | ALWAYS_RECALC;
  }

} // end xfacet_knot_energy_init()

/**************************************************************
*
*  function: facet_knot_energy()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others. Charge at vertex is area of star.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL xfacet_knot_energy(struct qinfo *v_info)
{ REAL ti,energy;

  ti = get_vertex_area_star(v_info->id);
  energy = ti*f_sums[ordinal(v_info->id)];
  return energy;
} // end xfacet_knot_energy()


/**************************************************************
*
*  function: facet_knot_energy_gradient()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others.
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL xfacet_knot_energy_gradient(struct qinfo *v_info)
{ REAL *x = pair_coord(v_info->id);
  vertex_id v_id;
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL rr,p;
  REAL power,halfpower;
  REAL ti,tj;  /* length weights of vertices, ti for home vertex */
  facetedge_id fe,start_fe,next_fe;
  REAL sumi,sumj,sumjj,area;
  REAL s11,s12,s22,side1[MAXCOORD],side2[MAXCOORD];
  REAL da[MAXCOORD],sum[MAXCOORD];

  ti = get_vertex_length_star(v_info->id);
  power = globals(exponent_param)->value.real;
  halfpower = power/2;
  for ( i = 0 ; i < SDIM ; i++ ) 
    v_info->grad[0][i] = 0.0; /* intialize gradient */

  /* distant change part */
  for ( i = 0 ; i < SDIM ; i++ ) sum[i] = 0.0;
  FOR_ALL_VERTICES(v_id)
  { REAL *y = pair_coord(v_id);

    tj = get_vertex_length_star(v_id);
    for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
    rr = SDIM_dot(d,d);
    if ( rr > 1e-12 ) /* don't do self */
     { p = power*tj/rr/pow(rr,halfpower);  /* inverse power potential */
       for ( i = 0 ; i < SDIM ; i++ ) 
          sum[i] -= p*d[i];
     }
  }
  for ( i = 0 ; i < SDIM ; i++ )
      v_info->grad[0][i] += ti*sum[i];
 
  /* area change part */
  /* go around all neighbor vertices */
  start_fe = get_vertex_fe(v_info->id);
  sumi = f_sums[ordinal(v_info->id)];
  if ( valid_id(start_fe) )
    for ( fe = start_fe ; ; )
    { 
      next_fe = inverse_id(get_next_facet(get_prev_edge(fe)));
      get_edge_side(get_fe_edge(fe),side1);
      get_edge_side(get_fe_edge(get_next_edge(fe)),side2);
      s11 = SDIM_dot(side1,side1);
      s12 = SDIM_dot(side1,side2);
      s22 = SDIM_dot(side2,side2);
      area = sqrt(s11*s22 - s12*s12);
      for ( i = 0 ; i < SDIM ; i++ )
         da[i] = (s12*side2[i] - s22*side1[i])/area/6;
      sumj = f_sums[ordinal(get_fe_headv(fe))];
      sumjj = f_sums[ordinal(get_fe_headv(next_fe))];
      for ( i = 0 ; i < SDIM ; i++ )
         v_info->grad[0][i] += sumj*da[i] + sumjj*da[i] + sumi*da[i];
      if ( next_fe == start_fe ) break;
      fe = next_fe;
    }
  return ti*sumi;
} // end xfacet_knot_energy_gradient()

/**************************************************************************/
/**************************************************************************


buck knot energy 

Suggested by Gregory Buck

Between pairs of edges, energy is 1/(d1+d2+d3+d4-2(L1+l2))
where d's are cross distances between vertices and L's are
edge lengths.  Idea is to provide infinite barrier to edge
crossing.

******************************************************************/

/**************************************************************
*
*  function: buck_knot_energy()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others. Charge at vertex is area of star.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL buck_knot_energy(struct qinfo *v_info)
{ edge_id e1 = v_info->id,e2;
  REAL *x1,*x2,*yy1,*y2; /* end coordinates */
  REAL d1,d2,d3,d4,L1,L2;
  REAL power,denom;
  REAL energy = 0.0;
  REAL dx[MAXCOORD];
  int j;

  power = globals(exponent_param)->value.real;
  x1 = pair_coord(get_edge_tailv(e1));
  x2 = pair_coord(get_edge_headv(e1));
  for ( j = 0 ; j < SDIM ; j++ ) dx[j] = x2[j] - x1[j];
  L1 = sqrt(SDIM_dot(dx,dx));
  FOR_ALL_EDGES(e2)
    { if ( e2 <= e1 ) continue; /* each pair once */
      yy1 = pair_coord(get_edge_tailv(e2));
      y2 = pair_coord(get_edge_headv(e2));
      for ( j = 0 ; j < SDIM ; j++ ) dx[j] = y2[j] - yy1[j];
      L2 = sqrt(SDIM_dot(dx,dx));
      for ( j = 0 ; j < SDIM ; j++ ) dx[j] = yy1[j] - x1[j];
      d1 = sqrt(SDIM_dot(dx,dx));
      if ( d1 <= 0.0 ) continue; /* prevent division by 0 */
      for ( j = 0 ; j < SDIM ; j++ ) dx[j] = yy1[j] - x2[j];
      d2 = sqrt(SDIM_dot(dx,dx));
      if ( d2 <= 0.0 ) continue; /* for adjacent edges     */
      for ( j = 0 ; j < SDIM ; j++ ) dx[j] = x2[j] - y2[j];
      d3 = sqrt(SDIM_dot(dx,dx));
      if ( d3 <= 0.0 ) continue; /* prevent division by 0 */
      for ( j = 0 ; j < SDIM ; j++ ) dx[j] = y2[j] - x1[j];
      d4 = sqrt(SDIM_dot(dx,dx));
      if ( d4 <= 0.0 ) continue; /* prevent division by 0 */
      denom = d1+d2+d3+d4-2*(L1+L2);
      if ( denom <= 0.0 )
         kb_error(1543,"Buck denominator nonpositive.\n",RECOVERABLE);

      energy += pow(denom ,-power);
    }
  return 2*energy; /* since each pair once */
} // end buck_knot_energy()

/**************************************************************
*
*  function: buck_knot_energy_gradient()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL buck_knot_energy_gradient(struct qinfo *v_info)
{ edge_id e1 = v_info->id,e2;
  REAL *x1,*x2,*yy1,*y2; /* end coordinates */
  REAL d1,d2,d3,d4,L1,L2;
  REAL power;
  REAL energy = 0.0;
  REAL denom,coeff;
  int i,j;
  REAL dL1[MAXCOORD], dL2[MAXCOORD], dd1[MAXCOORD], dd2[MAXCOORD], 
         dd3[MAXCOORD], dd4[MAXCOORD];

  for ( i = 0 ; i < 2 ; i++ )
     for ( j = 0 ; j < SDIM ; j++ ) v_info->grad[i][j] = 0.0;
  power = globals(exponent_param)->value.real;
  x1 = pair_coord(get_edge_tailv(e1));
  x2 = pair_coord(get_edge_headv(e1));
  for ( j = 0 ; j < SDIM ; j++ ) dL1[j] = x2[j] - x1[j];
  L1 = sqrt(SDIM_dot(dL1,dL1));
  FOR_ALL_EDGES(e2)
    { 
      yy1 = pair_coord(get_edge_tailv(e2));
      y2 = pair_coord(get_edge_headv(e2));
      for ( j = 0 ; j < SDIM ; j++ ) dL2[j] = y2[j] - yy1[j];
      L2 = sqrt(SDIM_dot(dL2,dL2));
      for ( j = 0 ; j < SDIM ; j++ ) dd1[j] = x1[j] - yy1[j];
      d1 = sqrt(SDIM_dot(dd1,dd1));
      if ( d1 <= 0.0 ) continue; /* prevent division by 0 */
      for ( j = 0 ; j < SDIM ; j++ ) dd2[j] = yy1[j] - x2[j];
      d2 = sqrt(SDIM_dot(dd2,dd2));
      if ( d2 <= 0.0 ) continue; /* for identical vertices */
      for ( j = 0 ; j < SDIM ; j++ ) dd3[j] = x2[j] - y2[j];
      d3 = sqrt(SDIM_dot(dd3,dd3));
      if ( d3 <= 0.0 ) continue; /* since contribution  */
      for ( j = 0 ; j < SDIM ; j++ ) dd4[j] = y2[j] - x1[j];
      d4 = sqrt(SDIM_dot(dd4,dd4));
      if ( d4 <= 0.0 ) continue; /* fixed at 0.  Burma Shave */
      denom = d1+d2+d3+d4-2*(L1+L2);
      if ( denom <= 0.0 )
         kb_error(1544,"Buck denominator nonpositive.\n",RECOVERABLE);

      energy += pow(denom ,-power);
      coeff = -2*power*pow(denom,-power-1);
      for ( j = 0 ; j < SDIM ; j++ )
         { v_info->grad[0][j] += coeff*(dd1[j]/d1 - dd4[j]/d4 + 2*dL1[j]/L1);
            v_info->grad[1][j] += coeff*(dd3[j]/d3 - dd2[j]/d2 - 2*dL1[j]/L1);
         }
    }
  return energy;
} // end buck_knot_energy_gradient()

/******************* bi_surface named method **********************

  Double integral over surface, i.e. all pairs of vertices  
  weighted with adjacent facet areas.  Adapted from facet_knot_energy.

  Uses arbitrary formula for energy, function of vector between
  vertices, instead of just power rule.  Formula is "scalar_integrand"
  in datafile definition.

  Also, vertex pairs it is evaluated over can be controlled.  Only
  those with different values of the vertex attribute "bi_surface_attr"
  will be included, if bi_surface_attr is defined; otherwise all pairs.

***********************************************************************/

/***************************************************************
*
*  function: bi_surface_init()
*
*  purpose: initialization for bi_surface()
*/

int bi_surface_attr; /* number of attribute */
char *bi_surface_attr_name = "bi_surface_attr";
REAL *bi_sums;  /* values for vertices */

void bi_surface_init(
  int mode, /* energy or gradient */
  struct method_instance *mi
)
{
  (void)mode;
  REAL *x;
  vertex_id v_id,vv_id; 
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL tj;  

  bi_surface_attr = find_attribute(VERTEX,bi_surface_attr_name);
  if ( bi_surface_attr >= 0 )
  { /* check proper type */
	  if ( EXTRAS(VERTEX)[bi_surface_attr].type != INTEGER_TYPE )
      kb_error(4927,
       "The type of vertex attribute bi_surface_attr must be integer.\n",
         RECOVERABLE);
  }

  /* basic sums */
  if ( bi_sums ) myfree((char*)bi_sums);
  bi_sums = (REAL *)mycalloc(web.skel[VERTEX].max_ord+1,sizeof(REAL));

  FOR_ALL_VERTICES(v_id)
  { int ordv = ordinal(v_id);
    int vattr=0;
    REAL val;
    REAL ti = vertex_area_share(v_id);
    x = pair_coord(v_id);
    if ( bi_surface_attr >= 0) 
      vattr = *(int*)get_extra(v_id,bi_surface_attr);
    FOR_ALL_VERTICES(vv_id)
    { 
      int vvattr;
      REAL *y = pair_coord(vv_id);
      int ordvv = ordinal(vv_id);
      if ( ordvv <= ordv ) continue;
      if ( bi_surface_attr >= 0) 
      { vvattr = *(int*)get_extra(vv_id,bi_surface_attr);
        if ( vvattr == vattr ) continue; /* only do for different values */
      }
      tj = vertex_area_share(vv_id);
      for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
      val = eval(mi->expr[0],d,v_id,NULL); 
      bi_sums[ordv] += tj*val;
      bi_sums[ordvv] += ti*val;
    }
  }
 
} // end bi_surface_init()

/**************************************************************
*
*  function: bi_surface_energy()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others. Charge at vertex is its share of area.
*
*  input: info about vertex is in global qinfo structure.
*
*/

REAL bi_surface_energy(struct qinfo *v_info)
{ REAL ti,energy;

  ti = vertex_area_share(v_info->id);
  energy = ti*bi_sums[ordinal(v_info->id)];
  return energy; /* because pair counts in both orders */
} // end bi_surface_energy()


/**************************************************************
*
*  function: bi_surface_gradient()
*  
*  purpose: calculates energy of one vertex due to potential
*              with all others.
*
*  input: info about vertex is in qinfo structure.
*
*/

REAL bi_surface_gradient(struct qinfo *v_info)
{ REAL *x = pair_coord(v_info->id);
  vertex_id v_id;
  int i;
  REAL d[MAXCOORD]; /* difference vector between vertices */
  REAL ti,tj;  /* area weights of vertices, ti for home vertex */
  REAL sum[MAXCOORD];
  int vattr = 0;
  struct method_instance *mi = METH_INSTANCE(v_info->method);

  if ( bi_surface_attr >= 0)
    vattr = *(int*)get_extra(v_info->id,bi_surface_attr);

  ti = vertex_area_share(v_info->id);
  for ( i = 0 ; i < SDIM ; i++ ) 
    v_info->grad[0][i] = 0.0; /* intialize gradient */

  /* distant change part */
  for ( i = 0 ; i < SDIM ; i++ ) sum[i] = 0.0;
  FOR_ALL_VERTICES(v_id)
  { REAL *y = pair_coord(v_id);
    REAL val;
	REAL partials[MAXCOORD];

    if ( bi_surface_attr >= 0)
    { int vvattr = *(int*)get_extra(v_id,bi_surface_attr);
      if ( vvattr == vattr )
        continue;
    }
    else
      if ( equal_id(v_id,v_info->id) )
        continue; /* don't do self */

    tj = vertex_area_share(v_id);
    for ( i = 0 ; i < SDIM ; i++ ) d[i] = x[i] - y[i];
    eval_all(mi->expr[0],d,SDIM,&val,partials,v_info->id);
    for ( i = 0 ; i < SDIM ; i++ ) 
      sum[i] += tj*partials[i];
  }
  for ( i = 0 ; i < SDIM ; i++ )
      v_info->grad[0][i] += 2*ti*sum[i];
 
  /* area change part; twice since each pair counts in both orders */
  add_area_share_gradient(v_info->id,bi_sums,v_info->grad[0]);

  return ti*bi_sums[ordinal(v_info->id)];
} // end bi_surface_gradient()

/**************************************************************************/
/**************************************************************************/

