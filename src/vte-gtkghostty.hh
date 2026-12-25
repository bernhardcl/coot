/*
 * src/vte-gtkghostty.hh
 *
 * Copyright 2026 by Bernhard Lohkamp
 *
 * This file is part of Coot
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation; either version 3 of the License, or (at
 * your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copies of the GNU General Public License and
 * the GNU Lesser General Public License along with this program; if not,
 * write to the Free Software Foundation, Inc., 51 Franklin Street,
 * Fifth Floor, Boston, MA, 02110-1301, USA.
 * See http://www.gnu.org/licenses/
 *
 */

#ifndef VTE_GTKGHOSTTY_HH
#define VTE_GTKGHOSTTY_HH

// Used by vte.cc instead of <vte/vte.h> when configured with --with-gtkghostty
// (USE_GTKGHOSTTY). It maps the few vte_terminal_*() calls that vte.cc uses
// onto gtkghostty, so that vte.cc can stay as it is for VTE.
//
// gtkghostty only renders a byte stream; it starts no process. So
// vte_terminal_spawn_async() below opens a GtkGhosttyPty and attaches it.
// vte_terminal_spawn_with_fds_async() is deliberately not provided: gtkghostty
// cannot hand extra fds to the child (see spawn_vte_helper() in vte.cc).

#include <cstring>
#include <gtk/gtk.h>
#include <gtkghostty.h>

#ifdef _WIN32
#include <winsock2.h>
#else
#include <sys/socket.h>
#include <unistd.h>
#endif

typedef GtkGhosttyTerminal VteTerminal;
#define VTE_TERMINAL(w) GTK_GHOSTTY_TERMINAL(w)
#define VTE_PTY_DEFAULT 0
typedef int VtePtyFlags;
typedef void (*VteTerminalSpawnAsyncCallback)(VteTerminal *terminal, GPid pid, GError *error, gpointer user_data);

static inline GtkWidget *vte_terminal_new() {
   // VTE has a "child-exited" signal, gtkghostty does not. Add one to the type
   // so that vte.cc's g_signal_connect(..., "child-exited", ...) is unchanged.
   static bool signal_added = false;
   if (!signal_added) {
      g_signal_new("child-exited", GTK_GHOSTTY_TYPE_TERMINAL, G_SIGNAL_RUN_LAST, 0,
                   nullptr, nullptr, nullptr, G_TYPE_NONE, 1, G_TYPE_INT);
      signal_added = true;
   }
   return gtk_ghostty_terminal_new();
}

static inline void vte_terminal_set_font(VteTerminal *t, const PangoFontDescription *font_desc) {
   gtk_ghostty_terminal_set_font_desc(t, font_desc);
}

static inline const PangoFontDescription *vte_terminal_get_font(VteTerminal *t) {
   // keep our own copy so that the ownership rules of the library do not matter here
   PangoFontDescription *fd = pango_font_description_copy(gtk_ghostty_terminal_get_font_desc(t));
   g_object_set_data_full(G_OBJECT(t), "coot-font-desc", fd,
                          reinterpret_cast<GDestroyNotify>(pango_font_description_free));
   return fd;
}

static inline void vte_terminal_set_scrollback_lines(VteTerminal *t, glong lines) {
   gtk_ghostty_terminal_set_scrollback_lines(t, lines < 0 ? 0 : static_cast<guint>(lines));
}

static inline void vte_terminal_set_scroll_on_output(VteTerminal *t, gboolean value) {
   gtk_ghostty_terminal_set_scroll_on_output(t, value);
}

// gtkghostty sets the colours in one call, VTE one at a time: remember the two
// colours per terminal and apply them together.
struct coot_ghostty_colors_t { GdkRGBA fg; GdkRGBA bg; bool has_fg; bool has_bg; };

static inline void coot_ghostty_apply_colors(VteTerminal *t) {
   coot_ghostty_colors_t *c = static_cast<coot_ghostty_colors_t *>(g_object_get_data(G_OBJECT(t), "coot-colors"));
   if (!c) return;
   gtk_ghostty_terminal_set_colors(t, c->has_fg ? &c->fg : nullptr, c->has_bg ? &c->bg : nullptr,
                                   c->has_fg ? &c->fg : nullptr, nullptr, 0);
}

static inline coot_ghostty_colors_t *coot_ghostty_colors(VteTerminal *t) {
   coot_ghostty_colors_t *c = static_cast<coot_ghostty_colors_t *>(g_object_get_data(G_OBJECT(t), "coot-colors"));
   if (!c) {
      c = g_new0(coot_ghostty_colors_t, 1);
      g_object_set_data_full(G_OBJECT(t), "coot-colors", c, g_free);
   }
   return c;
}

static inline void vte_terminal_set_color_foreground(VteTerminal *t, const GdkRGBA *fg) {
   coot_ghostty_colors_t *c = coot_ghostty_colors(t);
   c->fg = *fg;
   c->has_fg = true;
   coot_ghostty_apply_colors(t);
}

static inline void vte_terminal_set_color_background(VteTerminal *t, const GdkRGBA *bg) {
   coot_ghostty_colors_t *c = coot_ghostty_colors(t);
   c->bg = *bg;
   c->has_bg = true;
   coot_ghostty_apply_colors(t);
}

static inline void vte_terminal_paste_clipboard(VteTerminal *t) {
   gtk_ghostty_terminal_paste_clipboard(t);
}

static inline void vte_terminal_feed(VteTerminal *t, const char *data, gssize length) {
   gtk_ghostty_terminal_feed_data(t, reinterpret_cast<const guint8 *>(data),
                                  length < 0 ? strlen(data) : static_cast<gsize>(length));
}

// There is no exit signal in gtkghostty: poll the pty once a second and emit
// "child-exited" (see vte_terminal_new()) when the child has gone.
static inline gboolean coot_ghostty_poll_child(gpointer data) {
   GWeakRef *ref = static_cast<GWeakRef *>(data);
   GObject *t = static_cast<GObject *>(g_weak_ref_get(ref));
   if (!t) return G_SOURCE_REMOVE; // terminal has been destroyed
   GtkGhosttyPty *pty = static_cast<GtkGhosttyPty *>(g_object_get_data(t, "coot-pty"));
   gboolean keep = G_SOURCE_CONTINUE;
   if (!pty || !gtk_ghostty_pty_is_running(pty)) {
      g_signal_emit_by_name(t, "child-exited", 0);
      keep = G_SOURCE_REMOVE;
   }
   g_object_unref(t);
   return keep;
}

static inline void
vte_terminal_spawn_async(VteTerminal *t, VtePtyFlags pty_flags, const char *working_directory,
                         char **argv, char **envv, GSpawnFlags spawn_flags,
                         GSpawnChildSetupFunc child_setup, gpointer child_setup_data,
                         GDestroyNotify child_setup_data_destroy, int timeout,
                         GCancellable *cancellable, VteTerminalSpawnAsyncCallback callback,
                         gpointer user_data) {

   // pty_flags, spawn_flags (PATH is searched by the pty spawn), child_setup*,
   // timeout and cancellable have no equivalent and are ignored.
   GError *error = nullptr;
   guint columns = gtk_ghostty_terminal_get_columns(t);
   guint rows = gtk_ghostty_terminal_get_rows(t);
   GtkGhosttyPty *pty = gtk_ghostty_pty_spawn(argv, envv, working_directory,
                                              columns ? columns : 80, rows ? rows : 24, &error);
   if (pty) {
      gtk_ghostty_pty_attach(pty, t);
      g_object_set_data_full(G_OBJECT(t), "coot-pty", pty, g_object_unref);
      GWeakRef *ref = g_new0(GWeakRef, 1);
      g_weak_ref_init(ref, t);
      g_timeout_add_seconds_full(G_PRIORITY_DEFAULT, 1, coot_ghostty_poll_child, ref,
                                 [](gpointer p) { g_weak_ref_clear(static_cast<GWeakRef *>(p)); g_free(p); });
   }
   if (callback)
      callback(t, pty ? reinterpret_cast<GPid>(static_cast<intptr_t>(gtk_ghostty_pty_get_pid(pty)))
                      : reinterpret_cast<GPid>(static_cast<intptr_t>(-1)), error, user_data);
   g_clear_error(&error);
}

#endif // VTE_GTKGHOSTTY_HH
