using System;
using System.IO;
using FisheyeFriend.Core.Testing;
using NUnit.Framework;
using UnityEngine;

namespace FisheyeFriend.Tests
{
    /// <summary>
    /// Camera raw reading, developing and DNG writing, held to Tools/TestData/raw (see RawConformance). The full report goes
    /// to Tools/TestData/raw/raw-report.txt, and the DNGs written by the check to Tools/TestData/raw/written, so check_dng.py
    /// can have LibRaw read them. The real photos DSC01424.ARW and DSC01425.ARW are checked too when they are in
    /// Tools/TestData/raw/real.
    /// </summary>
    public class RawTests
    {
        [Test]
        public void Raw_ReadsDevelopsAndWritesLikeTheReferences()
        {
            string folder = Path.GetFullPath(Path.Combine(Application.dataPath, "..", "Tools", "TestData", "raw"));
            if (!File.Exists(Path.Combine(folder, "manifest.txt"))) Assert.Ignore("The raw test files aren't in " + folder);
            var watch = System.Diagnostics.Stopwatch.StartNew();
            var report = RawConformance.Run(folder, Path.Combine(folder, "written"));
            string text = "RAW check, " + DateTime.Now.ToString("yyyy-MM-dd HH:mm:ss") + ", Unity " + Application.unityVersion + ", " +
                          SystemInfo.operatingSystem + ", " + SystemInfo.processorCount + " cores\n" + report.Passed + " passed, " + report.Failed +
                          " failed, " + watch.ElapsedMilliseconds + " ms\n\n" + report.Text;
            File.WriteAllText(Path.Combine(folder, "raw-report.txt"), text);
            Debug.Log(text);
            Assert.AreEqual(0, report.Failed, text);
        }
    }
}
