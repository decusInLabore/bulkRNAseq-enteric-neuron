"""biologic_connection.py - python twin of biologic_connection.R (skill bulkRNAseq-main-build-biologic-website).

Internal bioLOGIC connection details (db_host, db_port, db_user, pwd_file) are NOT stored in the git repository.
The analysis settings record carries the placeholder "LOCAL_CONFIG" and the project-relative path of an untracked
local config (biologic.local_config, default envs/local_connections/biologic_db.local.json, mode 600).
Resolution per key: (a) explicit non-placeholder value in settings["biologic"], (b) the local config, (c) stop
with instructions - ask the analyst; never guess, search other projects or hard-code.

    from biologic_connection import bl_connection, bl_password
    conn = bl_connection(settings, project_root)   # dict(db_host, db_port, db_user, pwd_file)
    pwd = bl_password(conn)                        # never print, log or write

CLI check (prints which keys resolved and from where, never the values):
    python biologic_connection.py --settings design/<id>.analysis.settings.json --project-root <project>
"""
import json
import os
import sys

KEYS = ("db_host", "db_port", "db_user", "pwd_file")
LOCAL_CONFIG_DEFAULT = os.path.join("envs", "local_connections", "biologic_db.local.json")


class BiologicConnectionMissing(RuntimeError):
    pass


def is_placeholder(x):
    if x is None:
        return True
    if isinstance(x, str):
        s = x.strip()
        return s in ("", "LOCAL_CONFIG", "ASK") or (s.startswith("<") and s.endswith(">"))
    return False


def missing_message(project_root, cfg_path):
    msg = ("Internal bioLOGIC connection details (db_host, db_port, db_user, pwd_file) are not stored in this "
           "repository. If you are an internal BABS user re-purposing this code, ask the analyst for them and write "
           "them to %s (chmod 600) - see bulkRNAseq-main-build-biologic-website/README.md." % cfg_path)
    if not project_root:
        msg += " (project root unknown: set RN_PROJECT or pass project_root)"
    return msg


def bl_connection(settings, project_root=None, local_config=None, _sources=None):
    b = settings.get("biologic", settings)
    project_root = project_root if project_root is not None else os.environ.get("RN_PROJECT", "")
    local_config = local_config or os.environ.get("BIOLOGIC_LOCAL_CONFIG", "")
    if not local_config:
        local_config = b.get("local_config") if not is_placeholder(b.get("local_config")) else LOCAL_CONFIG_DEFAULT
    cfg_path = local_config if os.path.isabs(local_config) else os.path.join(project_root, local_config)

    out, src = {}, {}
    for k in KEYS:                                                     # (a) explicit values
        if not is_placeholder(b.get(k)):
            out[k], src[k] = b[k], "settings"
    need = [k for k in KEYS if k not in out]
    if need:
        if not os.path.exists(cfg_path):                               # (c) stop
            raise BiologicConnectionMissing(missing_message(project_root, cfg_path))
        with open(cfg_path) as fh:                                     # (b) local config
            loc = json.load(fh)
        for k in need:
            if not is_placeholder(loc.get(k)):
                out[k], src[k] = loc[k], "local_config"
        still = [k for k in KEYS if k not in out]
        if still:
            raise BiologicConnectionMissing(missing_message(project_root, cfg_path)
                                            + " Missing in the local config: %s." % ", ".join(still))
    out["db_port"] = int(out["db_port"])
    if not os.path.exists(out["pwd_file"]):
        raise BiologicConnectionMissing("The password file named in the local bioLOGIC config (%s) is not visible "
                                        "here (missing, or not bound into the container). Ask the analyst." % cfg_path)
    if _sources is not None:
        _sources.update(src)
    return out


def bl_password(conn):
    """First tab-separated field of the first line of pwd_file. Never print, log or write it."""
    with open(conn["pwd_file"]) as fh:
        return fh.readline().split("\t")[0].strip()


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--settings", required=True)
    ap.add_argument("--project-root", default=None)
    ap.add_argument("--local-config", default=None)
    a = ap.parse_args()
    src = {}
    try:
        bl_connection(json.load(open(a.settings)), a.project_root, a.local_config, _sources=src)
    except BiologicConnectionMissing as e:
        sys.exit(str(e))
    print("resolved: " + ", ".join("%s<-%s" % (k, src[k]) for k in KEYS))
