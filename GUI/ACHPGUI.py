import matplotlib
#Set the backend to be used for the rest of ACHP
matplotlib.use('WxAgg')

import wx
import os
import wx.adv
import time
import sys
import ACHPMainFrame
from guipaths import FROZEN, resource

class MySplashScreen(wx.adv.SplashScreen):
    """
    Create a splash screen widget.
    """
    def __init__(self, parent=None):
        # This is a recipe to a the screen.
        # Modify the following variables as necessary.
        aBitmap = wx.Image(name = resource('imgs','Splash.png')).ConvertToBitmap()
        splashStyle = wx.adv.SPLASH_CENTRE_ON_SCREEN | wx.adv.SPLASH_TIMEOUT
        splashDuration = 2 # milliseconds
        # Call the constructor with the above arguments in exactly the
        # following order.
        wx.adv.SplashScreen.__init__(self, aBitmap, splashStyle,
                                 splashDuration, parent)
        self.Bind(wx.EVT_CLOSE, self.OnExit)

        wx.Yield()

    def OnExit(self, evt):
        self.Hide()
        evt.Skip()  # Make sure the default handler runs too...

def selftest(MainFrame):
    """
    Check a build without user interaction: every image loaded and the default
    cycle solves. Returns the process exit code.
    """
    import glob
    import io
    import contextlib
    problems=[]
    for png in glob.glob(resource('imgs','*.png')):
        if not wx.Bitmap(png, wx.BITMAP_TYPE_ANY).IsOk():
            problems.append('could not load '+png)
    errors=[]
    MainFrame.ShowRunError=errors.append
    with contextlib.redirect_stdout(io.StringIO()):
        MainFrame.RunCode()
    problems+=errors
    if not problems:
        Cycle=MainFrame.Cycle
        print('ACHP self-test passed: COP=%0.4f, capacity=%0.1f W' % (Cycle.COP, Cycle.Capacity))
        if not 1 < Cycle.COP < 10:
            problems.append('implausible COP %g' % Cycle.COP)
    for p in problems:
        print('ACHP self-test FAILED: '+p)
    return 1 if problems else 0

def main():
    if FROZEN:
        # Relative output paths (e.g. the parametric CSV) should not land in the bundle
        os.chdir(os.path.expanduser('~'))
    app = wx.App(False)

    if '--selftest' in sys.argv:
        MainFrame = ACHPMainFrame.ACHPMainFrame(None, -1)
        code = selftest(MainFrame)
        MainFrame.Destroy()
        return code

    if '--nosplash' not in sys.argv:
        Splash=MySplashScreen()
        Splash.Show()
        time.sleep(1.0)
    
    MainFrame = ACHPMainFrame.ACHPMainFrame(None, -1)
    app.SetTopWindow(MainFrame)
    MainFrame.Maximize()
    MainFrame.Show()

    app.MainLoop()
    return 0

if __name__ == "__main__":
    sys.exit(main())