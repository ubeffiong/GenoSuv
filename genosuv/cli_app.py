"""Commands about starting GenoSuv itself: `genosuv desktop-icon`."""
from __future__ import annotations


def cmd_desktop_icon(a):
    from . import desktop
    argv = ["--project-root", a.project_root] if a.project_root else []
    if a.remove:
        argv.append("--remove")
    if a.no_desktop:
        argv.append("--no-desktop")
    return desktop.main(argv)


def register(sp):
    s = sp.add_parser("desktop-icon", help="put a GenoSuv icon on the desktop and in the applications menu (clicking it starts GenoSuv or brings its window back)")
    s.add_argument("--project-root", help="the GenoSuv folder that holds scripts/ (default: where this copy lives)")
    s.add_argument("--remove", action="store_true", help="take the icon away again")
    s.add_argument("--no-desktop", action="store_true", help="applications / Start menu only, not the desktop")
    s.set_defaults(f=cmd_desktop_icon)
