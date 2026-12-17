/* src/nulgraph.c does not define set_graphics_title(), which evalmore.c calls,
   so a build without graphics cannot link.  Supplied here to leave src/ alone. */
void set_graphics_title(int which, char *title) { (void)which; (void)title; }
