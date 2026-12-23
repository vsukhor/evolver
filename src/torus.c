/*************************************************************
*  This file is part of the Surface Evolver source code.     *
*  Programmer:  Ken Brakke, brakke@susqu.edu                 *
*************************************************************/

/*************************************************************
*
*      file:      torus.c
*
*      Purpose:  Functions dealing with symmetries of surface.
*                 Has the three functions for torus.
*                 If user wants to define his/her own symmetry
*                 group, write a file like this and put function
*                 names in registry.c.
*
*/

#include "include.h"

/*
         Group elements are encoded in two-bit fields in "wrap",
         one for each dimension, with "000001b" for positive wrap
         and "011111b" for negative wrap.  You are free to encode
         any way you want, but use wrap = 0 for the identity.
*/

/* specific case of torus symmetry representation */
/* these also defined in extern.h since torus built-in */
#ifndef TWRAPBITS
#define TWRAPBITS 6
#define POSWRAP    1
#define WRAPMASK  037
#define ALLWRAPMASK 03737373737
#define NEGWRAP    WRAPMASK
#define WRAPNUM(x) ( (x)>(1<<(TWRAPBITS-2)) ? (x)-(1<<(TWRAPBITS-1)) : (x))
#endif
#define TERRDETECT  06060606060

/*******************************************************************
*
*  function: torus_wrap
*
*  purpose:  Provide adjusted coordinates for vertices that get
*            wrapped around torus.  Serves as example for user-written
*            symmetry function.
*
*            This function uses the values of the torus periods read
*            in from the data file. 
*/

void torus_wrap(
  REAL *x,    /* original coordinates */
  REAL *y,    /* wrapped coordinates  */
  WRAPTYPE wrap  /* encoded symmetry group element, TWRAPBITS bits per dimension */
)
{
  int i,j;
  int wrapnum;

  if ( x != y )
     for ( i = 0 ; i < SDIM ; i++ ) y[i] = x[i];
  for ( i = 0 ; wrap != 0 ; i++, wrap >>= TWRAPBITS )
  { wrapnum =  WRAPNUM(wrap & WRAPMASK);
    if ( wrapnum )
       for ( j = 0 ; j < SDIM ; j++ )
          y[j] += wrapnum*web.torus_period[i][j];
  }
} // end torus_wrap()


/*******************************************************************
*
*  function: torus_form_pullback
*
*  purpose:  Pull back differentail forms at vertices that get
*                wrapped around torus.  Serves as example for user-written
*                symmetry function.
*
*                Torus is flat, so implementation is trivial copy.
*/

void torus_form_pullback(
  REAL *x,    /* original coordinates */
  REAL *xform, /* pulled back form */
  REAL *yform,    /* wrapped form, input  */
  WRAPTYPE wrap  /* encoded symmetry group element, 3 bits per dimension */
)
{
  (void)x; (void)wrap;
  memcpy((char*)xform,(char*)yform,SDIM*sizeof(REAL));
} // end torus_form_pullback()

/********************************************************************
*
*  function: torus_compose()
*
*  purpose:  do composition of two group elements
*
*/

WRAPTYPE torus_compose(
  WRAPTYPE wrap1, 
  WRAPTYPE wrap2  /* the elements to compose */
)
{ int w = (wrap1 + wrap2) & ALLWRAPMASK;
#ifdef _DEBUG
  int i;
  int ww = w;

  if ( verbose_flag )
  for ( i = 0, ww=w ; i < SDIM ; i++ )
  { switch(ww&WRAPMASK)
    { case 0: case POSWRAP: case NEGWRAP: break;
      default: kb_error(3917,"Bad wrap as result of torus_compose.\n",
         WARNING);
    }
    ww >>= TWRAPBITS; 
  }
 #endif
  if ( ~(wrap1|wrap2) & TERRDETECT & w )
    kb_error(4553,"Wrap out of bounds as result of torus_compose.\n",
         WARNING);
  return w;
} // end torus_compose()


/********************************************************************
*
*  function: torus_inverse()
*
*  purpose:  return inverse of group element.
*
*/

WRAPTYPE torus_inverse(WRAPTYPE wrap  /* the element invert */)
{
  return ((~ALLWRAPMASK)-wrap) & ALLWRAPMASK;
}

/********************************************************************
*
*  Coordinates for methods that compare pairs of elements.  Two elements 
*  that are not neighbors have no wrap between them, so these methods 
*  need the surface laid out in ordinary space.
*/

REAL *unwrapped_x;           /* MAXCOORD for each vertex ordinal, or NULL if not
                                torus, for pair_coord() */
static edge_id unwrap_bad;   /* edge that closes a path around the torus */
static REAL *unwrap_coords;  /* space for unwrapped_x */
static int *unwrap_parent;   /* vertex ordinal linked to; own one for root */
static int *unwrap_shift;    /* periods to add, relative to parent */
static int unwrap_max;       /* number of vertices there is space for */

/********************************************************************
*
*  function: unwrap_root()
*
*  purpose:  find the root vertex of the connected part of a vertex, and the 
*            number of periods to add to the vertex to be next to it.
*/
static int unwrap_root(
  int v,       /* vertex ordinal */
  int *shift   /* SDIM numbers, for return */
)
{ int i;

  for ( i = 0 ; i < SDIM ; i++ ) shift[i] = 0;
  while ( unwrap_parent[v] != v )
  { int p = unwrap_parent[v];
    /* shorten path for next time; the shift of a root is always 0 */
    for ( i = 0 ; i < SDIM ; i++ )
    { unwrap_shift[SDIM*v+i] += unwrap_shift[SDIM*p+i];
      shift[i] += unwrap_shift[SDIM*v+i];
    }
    v = unwrap_parent[v] = unwrap_parent[p];
  }
  return v;
} // end unwrap_root()

/********************************************************************
*
*  function: unwrap_link()
*
*  purpose:  record that two vertices are connected.
*
*  return:   0 if they already were connected in a way that differs by 
*            some periods, 1 otherwise.
*/
static int unwrap_link(
  vertex_id tail,
  vertex_id head,
  WRAPTYPE wrap   /* of head */
)
{ int tshift[MAXCOORD],hshift[MAXCOORD];
  int troot = unwrap_root(ordinal(tail),tshift);
  int hroot = unwrap_root(ordinal(head),hshift);
  int i;

  for ( i = 0 ; i < SDIM ; i++, wrap >>= TWRAPBITS )
    tshift[i] += WRAPNUM(wrap & WRAPMASK) - hshift[i];
  if ( troot == hroot )
  { for ( i = 0 ; i < SDIM ; i++ )
      if ( tshift[i] != 0 ) return 0;
  }
  else if ( troot < hroot )
  { unwrap_parent[hroot] = troot;
    for ( i = 0 ; i < SDIM ; i++ ) unwrap_shift[SDIM*hroot+i] = tshift[i];
  }
  else
  { unwrap_parent[troot] = hroot;
    for ( i = 0 ; i < SDIM ; i++ ) unwrap_shift[SDIM*troot+i] = -tshift[i];
  }
  return 1;
} // end unwrap_link()

/********************************************************************
*
*  function: unwrap_vertices()
*
*  purpose:  In torus model, find coordinates of all vertices with the
*            surface unwrapped into ordinary space, for pair_coord(). In each 
*            connected part, the vertex of lowest number stays in place.
*            A part that goes around the torus cannot be unwrapped, which
*            is left to check_unwrapped() to report.
*            To be called again whenever vertices may have moved.
*/
void unwrap_vertices(void)
{ edge_id e_id;
  facet_id f_id;
  vertex_id v_id;
  int i,j,k;
  int n = web.skel[VERTEX].max_ord + 1;

  unwrap_bad = NULLID;
  if ( !web.symmetry_flag || (sym_wrap != torus_wrap) 
         || (web.representation == SIMPLEX) )
  { unwrapped_x = NULL;
    return;
  }

  if ( n > unwrap_max )
  { if ( unwrap_coords )
    { myfree((char*)unwrap_coords);
      myfree((char*)unwrap_parent);
      myfree((char*)unwrap_shift);
    }
    unwrap_max = n + n/4;
    unwrap_coords = (REAL*)mycalloc(unwrap_max,MAXCOORD*sizeof(REAL));
    unwrap_parent = (int*)mycalloc(unwrap_max,sizeof(int));
    unwrap_shift = (int*)mycalloc(unwrap_max,MAXCOORD*sizeof(int));
  }
  for ( i = 0 ; i < n ; i++ ) unwrap_parent[i] = i;
  for ( i = 0 ; i < n*SDIM ; i++ ) unwrap_shift[i] = 0;

  FOR_ALL_EDGES(e_id)
  { vertex_id tail = get_edge_tailv(e_id);

    if ( !unwrap_link(tail,get_edge_headv(e_id),get_edge_wrap(e_id)) 
            && !valid_id(unwrap_bad) )
      unwrap_bad = e_id;
    /* vertices inside edges are next to the tail */
    if ( web.modeltype == QUADRATIC )
      unwrap_link(tail,get_edge_midv(e_id),0);
    else if ( web.modeltype == LAGRANGE )
    { vertex_id *v = get_edge_vertices(e_id);
      for ( k = 1 ; k < web.skel[EDGE].ctrlpts-1 ; k++ )
        unwrap_link(tail,v[k],0);
    }
  }
  if ( web.modeltype == LAGRANGE )
  { FOR_ALL_FACETS(f_id)
    { vertex_id *v = get_facet_vertices(f_id);
      for ( k = 0 ; k < web.skel[FACET].ctrlpts ; k++ )
        if ( get_vattr(v[k]) & Q_MIDFACET )
          unwrap_link(v[0],v[k],0);
    }
  }

  FOR_ALL_VERTICES(v_id)
  { int shift[MAXCOORD];
    REAL *x = get_coord(v_id);
    REAL *y = unwrap_coords + MAXCOORD*ordinal(v_id);

    unwrap_root(ordinal(v_id),shift);
    for ( j = 0 ; j < SDIM ; j++ )
    { REAL sum = x[j];
      for ( i = 0 ; i < SDIM ; i++ )
        if ( shift[i] ) sum += shift[i]*web.torus_period[i][j];
      y[j] = sum;
    }
    /* some methods use three coordinates even in the plane */
    for ( ; j < MAXCOORD ; j++ ) y[j] = 0.0;
  }
  unwrapped_x = unwrap_coords;
} // end unwrap_vertices()

/********************************************************************
*
*  function: check_unwrapped()
*
*  purpose:  Error if unwrap_vertices() found a part of the surface that
*            goes around the torus.
*/
void check_unwrapped(char *name  /* of method */)
{
  if ( unwrapped_x && valid_id(unwrap_bad) )
  { sprintf(errmsg,
"Method %s compares distant elements, so it cannot be used for a surface or\ncurve that goes around the torus, as the part with edge %s does.\n",
      name,ELNAME(unwrap_bad));
    kb_error(6115,errmsg,RECOVERABLE);
  }
} // end check_unwrapped()
  

/*********************************************************************
*
* function: torus_edge_unwrap()
*
* purpose: get wrap of edge to 0 (preliminary to deletion or other
*          topology change) so endpoints near as possible in 
*          a fundamental region.
*/
void torus_unwrap_edge(edge_id e_id)
{ edge_id pos_e = positive_id(e_id);
  vertex_id tailv,headv;
  REAL *x;
  WRAPTYPE wrap = get_edge_wrap(pos_e);
  WRAPTYPE tailwrap,headwrap;
  REAL u[MAXCOORD]; /* tail unit cell coords */
  int i;
  
  if ( wrap == 0 ) return;
  tailv = get_edge_tailv(pos_e);
  headv = get_edge_headv(pos_e);
  x = get_coord(tailv);
  matvec_mul(web.inverse_periods,x,u,SDIM,SDIM);
  tailwrap = 0;
  for ( i = SDIM-1 ; i >= 0 ; i-- )
  { tailwrap <<= TWRAPBITS;
    tailwrap |= ((int)(floor(u[i]))) & WRAPMASK;
  }   
  tailwrap = torus_inverse(tailwrap);
  headwrap = torus_compose(tailwrap,wrap);
  wrap_vertex(tailv,tailwrap);
  wrap_vertex(headv,headwrap);
} // end torus_unwrap_edge()

/*************************************************************
*
* Functions: Identity symmetry functions.
*/

void identity_wrap(
  REAL *x,    /* original coordinates */
  REAL *y,    /* wrapped coordinates  */
  WRAPTYPE wrap)  /* encoded symmetry group element, TWRAPBITS bits per dimension */
{
  (void)wrap;
  int i;

  if ( x != y )
     for ( i = 0 ; i < SDIM ; i++ ) 
       y[i] = x[i];
} // end identity_wrap()
     
void identity_form_pullback(
  REAL *x,    /* original coordinates */
  REAL *xform, /* pulled back form */
  REAL *yform,   /* wrapped form, input  */
  WRAPTYPE wrap)  /* encoded symmetry group element, 3 bits per dimension */
{
  (void)x; (void)wrap;
  memcpy((char*)xform,(char*)yform,SDIM*sizeof(REAL));
}

WRAPTYPE identity_compose(
    WRAPTYPE wrap1, WRAPTYPE wrap2)  /* the elements to compose */
{ (void)wrap1; (void)wrap2;
  return 0;
}

WRAPTYPE identity_inverse(WRAPTYPE wrap)  /* the element to invert */
{ (void)wrap;
  return 0;
}
 
void identity_unwrap_edge(edge_id e_id)
{ (void)e_id;
  }

