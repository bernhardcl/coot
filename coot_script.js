// Based on Sharex github pages: https://getsharex.com/downloads/

$(document).ready(function () {
      GetLatestReleaseInfo();
      GetLatest09ReleaseInfo();
   });

// ---- Build variants ---------------------------------------------------------
// Installers are named WinCoot-<version>[-<variant>].exe, e.g.
//    WinCoot-1.1.20.1.exe            (no suffix = DEFAULT_VARIANT)
//    WinCoot-1.1.20.1-clang64.exe
// Any suffix is picked up automatically as a new variant (arm64, ...).
// PRIMARY_VARIANT is the build behind the big download button, all others are
// shown as "Also available". If another build becomes the normal one, change
// PRIMARY_VARIANT (and DEFAULT_VARIANT, if the naming scheme changes too).
var PRIMARY_VARIANT = "mingw64";
var DEFAULT_VARIANT = "mingw64";
// Optional nicer labels, the variant name itself is used otherwise.
var VARIANT_LABELS = { "arm64": "arm64 (Windows on ARM)" };

function VariantLabel(variant) {
   return VARIANT_LABELS[variant] || variant;
}

function ParseInstaller(asset) {
   var m = asset.name.match(/^(.+?\d+(?:\.\d+)*)(?:-([A-Za-z0-9_]+))?\.exe$/);
   return m ? { base: m[1], variant: m[2] || DEFAULT_VARIANT } : null;
}

// Group the installers of a release by version ("sub releases" such as
// 1.1.20 and 1.1.20.1 may share one GitHub release), newest first.
// -> [ { base: "WinCoot-1.1.20.1", date: "...", builds: { variant: asset } } ]
function GroupBuilds(release) {
   var byBase = {};
   var groups = [];
   for (var i = 0; i < release.assets.length; i++) {
      var asset = release.assets[i];
      var p = ParseInstaller(asset);
      if (p === null) {
         continue;
      }
      if (!byBase[p.base]) {
         byBase[p.base] = { base: p.base, date: asset.created_at, builds: {} };
         groups.push(byBase[p.base]);
      }
      byBase[p.base].builds[p.variant] = asset;
      if (asset.created_at > byBase[p.base].date) {
         byBase[p.base].date = asset.created_at;
      }
   }
   groups.sort(function (a, b) { return a.date < b.date ? 1 : (a.date > b.date ? -1 : 0); });
   return groups;
}

// Variant names of a group: primary first, the rest alphabetically.
function VariantOrder(builds) {
   var names = Object.keys(builds).sort();
   var idx = names.indexOf(PRIMARY_VARIANT);
   if (idx > 0) {
      names.splice(idx, 1);
      names.unshift(PRIMARY_VARIANT);
   }
   return names;
}

function PrimaryVariant(group) {
   return group.builds[PRIMARY_VARIANT] ? PRIMARY_VARIANT : VariantOrder(group.builds)[0];
}

function Md5Url(release, asset) {
   for (var i = 0; i < release.assets.length; i++) {
      if (release.assets[i].name === asset.name + ".md5sum") {
         return release.assets[i].browser_download_url;
      }
   }
   return null;
}

// Fill <div class="coot-other-builds"> with links to the non-primary builds.
function FillOtherBuilds(group, primary) {
   var container = $(".coot-other-builds").empty();
   var others = VariantOrder(group.builds).filter(function (v) { return v !== primary; });
   if (others.length === 0) {
      container.hide();
      return;
   }
   container.append(document.createTextNode("Also available: "));
   for (var i = 0; i < others.length; i++) {
      if (i > 0) {
         container.append(document.createTextNode(" \u00b7 "));
      }
      container.append($("<a>")
         .attr("href", group.builds[others[i]].browser_download_url)
         .attr("title", group.builds[others[i]].name)
         .text(VariantLabel(others[i])));
   }
   container.show();
}

function GetLatestReleaseInfo() {

   $.getJSON("https://api.github.com/repos/bernhardcl/coot/releases/latest").done(function (release) {
         var groups = GroupBuilds(release);
         if (groups.length === 0) {
            return;
         }
         var group = groups[0];
         var primary = PrimaryVariant(group);
         var asset = group.builds[primary];
         var downloadCount = 0;
         for (var i = 0; i < release.assets.length; i++) {
            downloadCount += release.assets[i].download_count;
         }
         var oneHour = 60 * 60 * 1000;
         var oneDay = 24 * oneHour;
         var dateDiff = new Date() - new Date(asset.updated_at);
         var timeAgo;
         if (dateDiff < oneDay)
            {
               timeAgo = (dateDiff / oneHour).toFixed(1) + " hours ago";
            }
         else
            {
               timeAgo = (dateDiff / oneDay).toFixed(1) + " days ago";
            }

         var releaseInfo = group.base + " was updated " + timeAgo + " and downloaded " + downloadCount.toLocaleString() + " times.";
         $(".coot-download-href").attr("href", asset.browser_download_url);
         $(".coot-download-action").attr("action", asset.browser_download_url);
         $(".coot-download-info").attr("value", "Download " + group.base);
         $(".release-info").text(releaseInfo);
         $(".version-info").text(group.base);
         FillOtherBuilds(group, primary);
      });
}

function GetLatest09ReleaseInfo() {
   // /releases/latest only gives the newest (1.x) release, so take the
   // newest stable 0.9 release with assets from the full release list.
   // N.B. class names starting with a digit (09-...) are not valid in a
   // plain CSS class selector, so use attribute selectors instead.

   $.getJSON("https://api.github.com/repos/bernhardcl/coot/releases?per_page=100").done(function (json) {
         var release = null;
         for (var i = 0; i < json.length; i++) {
            var r = json[i];
            if (r.prerelease || r.draft || r.assets.length === 0) {
               continue;
            }
            var versionMatch = r.tag_name.match(/(\d+)\.(\d+)/) ||
                               r.name.match(/(\d+)\.(\d+)/);
            if (versionMatch && versionMatch[1] === "0" && versionMatch[2] === "9") {
               if (release === null || new Date(r.published_at) > new Date(release.published_at)) {
                  release = r;
               }
            }
         }
         if (release === null) {
            return;
         }

         var asset = release.assets[0];
         $("[class~='09-coot-download-href']").attr("href", asset.browser_download_url);
         $("[class~='09-coot-download-action']").attr("action", asset.browser_download_url);
         $("[class~='09-coot-download-info']").attr("value", "Download " + release.name);
         $("[class~='09-version-info']").text(release.name);
      });
}

function GetReleases(repo, preReleaseFilter, versionFilter, showDownloadCounts) {
   // preReleaseFilter: "releases" (only stable), "prereleases" (only pre-releases), "all" (both)
   // versionFilter: "all", "0.9", "1.x" (or "latest" for non-0.9)
   // showDownloadCounts: true/false (default true)
   // One row per build (version), listing all variants (mingw64, clang64, ...)

   if (typeof showDownloadCounts === 'undefined') {
      showDownloadCounts = true;
   }

   $.getJSON("https://api.github.com/repos/" + repo + "/releases").done(function(json) {

      for (var i = 0; i < json.length; i++) {
         var release = json[i];

         if (release.assets.length === 0) {
            continue;
         }

         // Pre-release filtering
         var includeByPreRelease = false;
         if (preReleaseFilter === "all") {
            includeByPreRelease = true;
         } else if (preReleaseFilter === "releases") {
            includeByPreRelease = !release.prerelease;
         } else if (preReleaseFilter === "prereleases") {
            includeByPreRelease = release.prerelease;
         }

         if (!includeByPreRelease) {
            continue;
         }

         // Version filtering
         var includeByVersion = false;
         // Extract major version (first number after common prefixes)
         var versionMatch = release.tag_name.match(/(\d+)\.\d+/) ||
                            release.name.match(/(\d+)\.\d+/);
         var majorVersion = versionMatch ? versionMatch[1] : null;
         if (versionFilter === "all") {
            includeByVersion = true;
         } else if (versionFilter === "0.9") {
            includeByVersion = (majorVersion === "0");
         } else if (versionFilter === "1.x" || versionFilter === "latest") {
            includeByVersion = (majorVersion === "1");
         }

         if (!includeByVersion) {
            continue;
         }

         var groups = GroupBuilds(release);
         if (groups.length === 0) {
            // no recognisable installer name: fall back to the first asset
            var fallback = { base: release.name, date: release.assets[0].created_at, builds: {} };
            fallback.builds[DEFAULT_VARIANT] = release.assets[0];
            groups = [fallback];
         }

         for (var g = 0; g < groups.length; g++) {
            $(".table-downloads tbody").append(BuildRow(release, groups[g], showDownloadCounts));
         }
      }

      $(".table-downloads").show();
   });
}

function BuildRow(release, group, showDownloadCounts) {
   var variants = VariantOrder(group.builds);
   var primaryAsset = group.builds[PrimaryVariant(group)];
   var downloadCount = 0;
   var downloadCell = $("<td>");

   for (var j = 0; j < variants.length; j++) {
      var asset = group.builds[variants[j]];
      var fileSize = Math.round(asset.size / (1024*1024));
      var md5sum_url = Md5Url(release, asset);
      downloadCount += asset.download_count;

      var line = $("<div>")
         .append($("<a>")
            .attr("href", asset.browser_download_url)
            .attr("title", asset.name)
            .text(VariantLabel(variants[j]) + " installer"))
         .append(document.createTextNode(" (" + fileSize.toLocaleString() + " MB"));
      if (md5sum_url) {
         line.append(document.createTextNode(", "))
             .append($("<a>").attr("href", md5sum_url).text("md5sum"));
      }
      if (showDownloadCounts) {
         line.append(document.createTextNode(", " + asset.download_count.toLocaleString() + " downloads"));
      }
      line.append(document.createTextNode(")"));
      downloadCell.append(line);
   }

   var row = $("<tr>")
      .append($("<td>")
         .append($("<a>")
            .attr("href", release.html_url)
            .text(group.base)
         )
      )
      .append(downloadCell)
      .append($("<td>")
         .text(new Date(primaryAsset.updated_at).toLocaleString())
      );

   // Conditionally add download count column
   if (showDownloadCounts) {
      row.append($("<td>")
         .text(downloadCount.toLocaleString())
      );
   }
   return row;
}
