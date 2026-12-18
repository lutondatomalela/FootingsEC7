// FootingsEC7 Windows launcher. No third-party binaries are embedded.
using System;
using System.IO;
using System.Text;
using System.Diagnostics;
using System.Windows.Forms;

internal static class Launcher
{
    // Quote exactly according to Windows CommandLineToArgvW conventions.
    private static string Quote(string value)
    {
        StringBuilder b = new StringBuilder("\"");
        int slashes = 0;
        foreach (char c in value)
        {
            if (c == '\\') { slashes++; continue; }
            if (c == '"') { b.Append('\\', slashes * 2 + 1); b.Append('"'); }
            else { b.Append('\\', slashes); b.Append(c); }
            slashes = 0;
        }
        b.Append('\\', slashes * 2);
        b.Append('"');
        return b.ToString();
    }

    [STAThread]
    public static int Main(string[] args)
    {
        bool smoke = (args.Length == 2 &&
            (args[0] == "--runtime-smoke" || args[0] == "--runtime-smoke-no-engine")) ||
            (args.Length == 4 && args[0] == "--r03c-study");
        try
        {
            string root = AppDomain.CurrentDomain.BaseDirectory;
            string venv = Path.Combine(root, ".venv");
            string ready = Path.Combine(venv, "footings-ready.txt");
            string python = Path.Combine(venv, "Scripts", smoke ? "python.exe" : "pythonw.exe");
            string script = Path.Combine(root, "FootingsEC7.py");
            if (!File.Exists(ready) || !File.Exists(python) || !File.Exists(script) ||
                File.ReadAllText(ready).Trim() != "FootingsEC7 3.0.1 base runtime ready")
            {
                if (!smoke) MessageBox.Show(
                    "Extraia todos os ficheiros e execute Instalar_FootingsEC7_Windows.bat. " +
                    "Depois volte a abrir FootingsEC7.exe.",
                    "FootingsEC7 — instalação necessária", MessageBoxButtons.OK, MessageBoxIcon.Information);
                return 2;
            }
            ProcessStartInfo info = new ProcessStartInfo();
            info.FileName = python;
            info.WorkingDirectory = root;
            info.UseShellExecute = false;
            info.CreateNoWindow = true;
            StringBuilder command = new StringBuilder("-E -s -B ");
            command.Append(Quote(script));
            foreach (string arg in args) { command.Append(' '); command.Append(Quote(arg)); }
            info.Arguments = command.ToString();
            using (Process child = Process.Start(info))
            {
                if (child == null) throw new InvalidOperationException("Não foi possível iniciar o programa.");
                child.WaitForExit();
                return child.ExitCode;
            }
        }
        catch (Exception ex)
        {
            if (!smoke) MessageBox.Show(ex.Message, "FootingsEC7 — erro de arranque",
                MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 1;
        }
    }
}
