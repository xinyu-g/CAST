"""Run external/GTM/gtm.py with a high recursion limit in a thread with a large stack (2,460-taxon trees).

  python gtm_run.py <gtm.py arguments>
"""
import os, runpy, sys, threading
GTM = os.path.realpath(f"{os.path.dirname(os.path.abspath(__file__))}/../external/GTM/gtm.py")
sys.setrecursionlimit(200000)
threading.stack_size(1 << 29)
sys.argv = [GTM] + sys.argv[1:]
sys.path.insert(0, os.path.dirname(GTM))
err = []


def main():
    try:
        runpy.run_path(GTM, run_name="__main__")
    except SystemExit as e:
        if e.code:
            err.append(e.code)
    except BaseException as e:  # noqa
        err.append(repr(e))
        raise


t = threading.Thread(target=main)
t.start()
t.join()
sys.exit(1 if err else 0)
