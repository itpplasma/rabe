window.BENCHMARK_DATA = {
  "lastUpdate": 1798554079195,
  "repoUrl": "https://github.com/itpplasma/rabe",
  "entries": {
    "Benchmark": [
      {
        "commit": {
          "author": {
            "email": "100583655+GeorgGrassler@users.noreply.github.com",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "cdbff9ad2a86ed770d6a855255bfd64cc8b7fa2c",
          "message": "remove: python (#65)",
          "timestamp": "2026-05-18T13:49:21+02:00",
          "tree_id": "d3ffb1f0492357e94c25a4d7bb49f855c6eb6d36",
          "url": "https://github.com/itpplasma/rabe/commit/cdbff9ad2a86ed770d6a855255bfd64cc8b7fa2c"
        },
        "date": 1779105217501,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0021,
            "unit": "ratio",
            "extra": "current: 58160 ms, baseline: 58040 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 58160,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "100583655+GeorgGrassler@users.noreply.github.com",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "eedaf245c2704b92c92862476d009a2bbb73dd0b",
          "message": "Update/quadpack (#64)\n\n* use: modern quadpack\n\n* update: golden record\n\n* update: README\n\n* update: third party dir name",
          "timestamp": "2026-05-18T15:25:15+02:00",
          "tree_id": "a8ba4577dddf1d4a8636b1641b8b712dc193bc1f",
          "url": "https://github.com/itpplasma/rabe/commit/eedaf245c2704b92c92862476d009a2bbb73dd0b"
        },
        "date": 1779110972501,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0126,
            "unit": "ratio",
            "extra": "current: 59570 ms, baseline: 58830 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 59570,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "100583655+GeorgGrassler@users.noreply.github.com",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "45717986d1bb5079e703930ddf9810ed1aeb7198",
          "message": "Fix/git in build (#66)\n\n* use: main in case of empty branch\n\nIf the current directory is not a git repo, BRANCH is empty but still\nleads to a BRANCH_EXISTS as git ls-remote --heads ${REPO_URL} ${BRANCH}\ngives back all remote branches without failure.\n\n* let: git fail gracefully\n\nIf the directory is not a git repo, the build now still goes through,\nbut sets \"unknown\" as the git hash.\n\n* add: hard git dependance\n\nThe build process requires git for fetching dependencies.",
          "timestamp": "2026-05-18T16:10:40+02:00",
          "tree_id": "14147fa9ab5417fcb4b8182331a8ed798d762483",
          "url": "https://github.com/itpplasma/rabe/commit/45717986d1bb5079e703930ddf9810ed1aeb7198"
        },
        "date": 1779113687026,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.004,
            "unit": "ratio",
            "extra": "current: 59530 ms, baseline: 59290 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 59530,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "100583655+GeorgGrassler@users.noreply.github.com",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "550ccebd7993311d30e2598db981bc0624dbff2e",
          "message": "update/doc (#69)\n\n* added plotting scripts to golden record example\n\n* extended README",
          "timestamp": "2026-05-19T14:52:44+02:00",
          "tree_id": "22e5263cde53b19828ef70a4dcbcb59f4e591f2e",
          "url": "https://github.com/itpplasma/rabe/commit/550ccebd7993311d30e2598db981bc0624dbff2e"
        },
        "date": 1779195397696,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9962,
            "unit": "ratio",
            "extra": "current: 68150 ms, baseline: 68410 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 68150,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "100583655+GeorgGrassler@users.noreply.github.com",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "92dce3845f77fd887df86246c92894c1609646c0",
          "message": "check: origin with tol (#67)\n\n* check: origin with tol\n\nDue to the field slightly violating stellator symmetry, the minimum\nmight not lie at the minimum (including error tolerances). We therefore\ncheck the the B value difference between the origin and the found\nminimum is below the symmetry violation.\n\n* archive: git snapeshot",
          "timestamp": "2026-05-19T17:19:10+02:00",
          "tree_id": "677f0c24b01393e3d23f42fe95ca8a59b23970c6",
          "url": "https://github.com/itpplasma/rabe/commit/92dce3845f77fd887df86246c92894c1609646c0"
        },
        "date": 1779204184312,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9922,
            "unit": "ratio",
            "extra": "current: 71040 ms, baseline: 71600 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 71040,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "100583655+GeorgGrassler@users.noreply.github.com",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "e9e2a47ebe446ab00c97c14d681f8a73de48eb82",
          "message": "Release/improvements (#70)\n\n* write: dat file and update README\n\n* specify: surfaces with range\n\n* rename: output coefficients\n\n* use: explicit env\n\nwe only use it for libneo and want to avoid overlap with other common env names\n\n* change: executable extension\n\n* update: README\n\n* make: build generator choice explicit\n\n* export: PDF on tag release\n\n* update: golden record and adjust tolerances",
          "timestamp": "2026-05-20T18:37:28+02:00",
          "tree_id": "eca7aae813ae9db07ed199ea16001042a4796a18",
          "url": "https://github.com/itpplasma/rabe/commit/e9e2a47ebe446ab00c97c14d681f8a73de48eb82"
        },
        "date": 1779295315160,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0182,
            "unit": "ratio",
            "extra": "current: 72580 ms, baseline: 71280 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 72580,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "100583655+GeorgGrassler@users.noreply.github.com",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "efcf0b27e60479fb1f1155648661122ae067eb43",
          "message": "specify: tolerance as field property (#71)\n\nDepending on the field type, the numerical value of B can deviate from the physics value of B. This puts a limit on how good certain physics properties like stellarator symmetry can be fulfilled. The information is bound to the field.",
          "timestamp": "2026-05-21T10:20:52+02:00",
          "tree_id": "ae2af2a7800c5b91b34a9c8199ed82276fc22d1a",
          "url": "https://github.com/itpplasma/rabe/commit/efcf0b27e60479fb1f1155648661122ae067eb43"
        },
        "date": 1779351898836,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9943,
            "unit": "ratio",
            "extra": "current: 71530 ms, baseline: 71940 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 71530,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "100583655+GeorgGrassler@users.noreply.github.com",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "a8c3b21d89dc46fb63faeb172d58f7b62a3dd206",
          "message": "58 prepare codebase for public release remove mandatory suitesparse dependency (#74)\n\n* replace: neo_field_t by analytic fields\n\nAnd correct analytical estimate formula.\n\n* move: neo_field_t to rabe_internal\n\n* move: data/field files to rabe_internal\n\n* use: explicit CMake dir locations\n\n- PROJECT_* instead of CMAKE_* i.e. always in respect to the project CMakeList\n- CMAKE_CURRENT_LIST_DIR for relative to the current CMakeList\n- CMAKE_CURRENT_BINARY_DIR for the mirrored project location in the build directory (i.e. the patched .git_version)\n\n* add: internal as submodul\n\n* update: docs",
          "timestamp": "2026-05-22T17:32:17+02:00",
          "tree_id": "327eab7496399af75c26be24ac6b6eb86375661f",
          "url": "https://github.com/itpplasma/rabe/commit/a8c3b21d89dc46fb63faeb172d58f7b62a3dd206"
        },
        "date": 1779464186478,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9905,
            "unit": "ratio",
            "extra": "current: 71170 ms, baseline: 71850 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 71170,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "albert@tugraz.at",
            "name": "Christopher Albert",
            "username": "krystophny"
          },
          "committer": {
            "email": "albert@tugraz.at",
            "name": "Christopher Albert",
            "username": "krystophny"
          },
          "distinct": true,
          "id": "2fac90c7d2e55aad911afbceab0249649fe4774c",
          "message": "Widen golden-record tolerance for cross-platform runs\n\nmacOS ARM and Linux x86 builds diverge at ~3e-9 relative for most\noutputs and ~4e-7 for Lambda_A through libm and adaptive-quadrature\ndifferences. rtol=1e-10 failed on any machine other than the one\nthat produced the expected record; 1e-6 still catches algorithmic\nregressions, which start at 1e-3 in practice.",
          "timestamp": "2026-06-10T19:36:45+02:00",
          "tree_id": "053728382e77ea0b9c7824f95377001d6932b117",
          "url": "https://github.com/itpplasma/rabe/commit/2fac90c7d2e55aad911afbceab0249649fe4774c"
        },
        "date": 1781113186698,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0005,
            "unit": "ratio",
            "extra": "current: 38580 ms, baseline: 38560 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 38580,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "albert@tugraz.at",
            "name": "Christopher Albert",
            "username": "krystophny"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "baabd080e77a0a46d8630ae929fff3b297dba336",
          "message": "Revert quadpack link and golden tolerance changes (#86)\n\nReverts 32566ea and 2fac90c.",
          "timestamp": "2026-06-10T20:09:36+02:00",
          "tree_id": "18233626bf914324cb5dd1adc4de5a51fccd810e",
          "url": "https://github.com/itpplasma/rabe/commit/baabd080e77a0a46d8630ae929fff3b297dba336"
        },
        "date": 1781115213754,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9956,
            "unit": "ratio",
            "extra": "current: 70650 ms, baseline: 70960 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 70650,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "100583655+GeorgGrassler@users.noreply.github.com",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "8d14bbc6506b28af02ac455bed755abde93bb18f",
          "message": "Merge pull request #85 from GeorgGrassler/main\n\nupdate: upstream",
          "timestamp": "2026-06-10T20:32:35+02:00",
          "tree_id": "821fc7253b64c76b7dccabce8d2c7894c22a3ec6",
          "url": "https://github.com/itpplasma/rabe/commit/8d14bbc6506b28af02ac455bed755abde93bb18f"
        },
        "date": 1781116605200,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0027,
            "unit": "ratio",
            "extra": "current: 71470 ms, baseline: 71280 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 71470,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "94d849409e5927afc13f94c483aa294f30901b99",
          "message": "ci: run checks in the merge queue, Benchmark history on main again (#149)\n\n* ci: run checks in the merge queue, Benchmark history on main again\n\ntest, Golden Record and Benchmark run on merge_group. Benchmark runs in\nthe queue and on push to main (stores the history again, lost when the\npush trigger was removed); on PRs its job is skipped.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* ci: Benchmark runs on PRs again\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* Require the maintainer's review via CODEOWNERS\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n---------\n\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>",
          "timestamp": "2026-11-27T18:32:46Z",
          "tree_id": "b5e23345ac2b336b1049d67e7f61022eced90d66",
          "url": "https://github.com/itpplasma/rabe/commit/94d849409e5927afc13f94c483aa294f30901b99"
        },
        "date": 1795805114175,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9968,
            "unit": "ratio",
            "extra": "current: 31060 ms, baseline: 31160 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 31060,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "2f375d0c5d812005e84b1242ec7cac4798146363",
          "message": "feat: boozmn spline grid as input; electric_rabe loader by field_type (#155)\n\n* feat: boozmn spline grid as input (n_rho, n_theta, n_zeta)\n\nThe boozmn loader used libneo's fixed 30 x 48 x 96 grid. For CIEMAT QI,\nderivatives of |B| change by 0.6 % when n_theta goes from 48 to 96.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n(cherry picked from commit 5ea10066a0b97c8f22302a7a3d8353e41332ea3f)\n\n* feat: electric_rabe selects the field loader by field_type\n\nSame selection as rabe.x, so electric_rabe can read boozmn files.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n(cherry picked from commit a10d4a0ee73e2e7b3197aabbcd3383ea3b0bd508)\n\n* update: Readme\n\n---------\n\nCo-authored-by: Bot <bot@nt-b070.wlcli.tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: GeorgGrassler <100583655+GeorgGrassler@users.noreply.github.com>",
          "timestamp": "2026-11-28T18:00:12Z",
          "tree_id": "0fcfcbe767962de1f19cf30203eee646da1aa2f7",
          "url": "https://github.com/itpplasma/rabe/commit/2f375d0c5d812005e84b1242ec7cac4798146363"
        },
        "date": 1795889524067,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.998,
            "unit": "ratio",
            "extra": "current: 25460 ms, baseline: 25510 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 25460,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "0f8812af9200b0b14acc545ad4f2f0b5aa5ef55c",
          "message": "fix: electric_rabe applies the covariant factor twice in prefactor_A (on main) (#151)\n\n* fix: electric_rabe applies the covariant factor twice in prefactor_A\n\nflock%I_ref contains the covariant factor since 857dc93 (Handle covariant\ncomponents); get_g_modes_from_fieldlines multiplied by it again, so the\nboundary-layer term (1/sqrt(nu_star)) was too large by sqrt(B_phi + iota B_theta).\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* remove: comment\n\n---------\n\nCo-authored-by: bot <bot@tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: GeorgGrassler <100583655+GeorgGrassler@users.noreply.github.com>",
          "timestamp": "2026-11-28T18:25:05Z",
          "tree_id": "8ec1a532a0939b3f0197846b78f099745de9bb64",
          "url": "https://github.com/itpplasma/rabe/commit/0f8812af9200b0b14acc545ad4f2f0b5aa5ef55c"
        },
        "date": 1795890955817,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9916,
            "unit": "ratio",
            "extra": "current: 30840 ms, baseline: 31100 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 30840,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "21434fc92d1a29429aab01fe2102f9c7258c7be3",
          "message": "Optional field line diagnostic per surface: flocks_dir/flock_<k>.nc (#152)\n\n* feat: rabe writes the field lines per surface to fieldlines.nc\n\nLabels, maxima bounding the well and delta_eta of each field line, so the\nviolation of omnigenity at the maxima can be inspected.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* feat: field line diagnostic per surface into flocks_dir instead of fieldlines.nc\n\nIf flocks_dir is set, rabe checks at startup that it is writable and writes\neach flock to flocks_dir/flock_<k>.nc right after it is computed: the flock\nscalars and the field line components along their own dimension, no padding.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* fix: missing continuation after flocks_dir in rabe_config from the main merge\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* udpate: docs\n\n* add: dir as input\n\n---------\n\nCo-authored-by: Bot <bot@nt-b240.wlcli.tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: Bot <bot@nt-f144.wlcli.tugraz.at>\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: GeorgGrassler <100583655+GeorgGrassler@users.noreply.github.com>\nCo-authored-by: Georg Grassler <georg.grassler@tugraz.at>",
          "timestamp": "2026-11-28T20:20:27Z",
          "tree_id": "46ca5e349ee80a26aebe2578da79a95060c9fe99",
          "url": "https://github.com/itpplasma/rabe/commit/21434fc92d1a29429aab01fe2102f9c7258c7be3"
        },
        "date": 1795897878548,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9892,
            "unit": "ratio",
            "extra": "current: 15570 ms, baseline: 15740 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 15570,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "5a184bc59db1cca567a4ed68875336f50e78b130",
          "message": "golden: electric_rabe with 8 field lines so prefactor_A enters lambda_off (#158)\n\n* golden: electric_rabe with 8 field lines so the 1/sqrt(nu_star) term contributes\n\nWith 4 field lines iota_p is approximated by -pi/2: S_A vanishes in mode 1\nand mode 2 is the Nyquist mode, so lambda_off did not depend on prefactor_A.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe record with 8 field lines from a clean build of 75de2d6\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n---------\n\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>",
          "timestamp": "2026-11-28T20:27:28Z",
          "tree_id": "1358414ab944a92ab087bd1164072a3b098c3536",
          "url": "https://github.com/itpplasma/rabe/commit/5a184bc59db1cca567a4ed68875336f50e78b130"
        },
        "date": 1795898298341,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0178,
            "unit": "ratio",
            "extra": "current: 16000 ms, baseline: 15720 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 16000,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "b2a8f8b71bc4b464f0d3f3da641f7a6b9b9784c4",
          "message": "rational_approx: best approximation instead of last convergent (#153)\n\n* fix: rational_approx returns the best approximation, not the last convergent\n\nWhen the next convergent does not fit, the largest semiconvergent that does\ncan be closer. For QI with iota_p/2pi = iota/8 = 0.109 and 8 field lines the\nlast convergent was 0/1, i.e. iota ~ 0; the best approximation is 1/8.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* test: drop the 0.1094 case of rational_approx\n\nIt takes the same branch as the sqrt(2) case.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n---------\n\nCo-authored-by: Bot <bot@nt-b070.wlcli.tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: GeorgGrassler <100583655+GeorgGrassler@users.noreply.github.com>",
          "timestamp": "2026-11-28T20:35:14Z",
          "tree_id": "46ff39b6a2a948540d70a880bcf78469ce84efdc",
          "url": "https://github.com/itpplasma/rabe/commit/b2a8f8b71bc4b464f0d3f3da641f7a6b9b9784c4"
        },
        "date": 1795898805056,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.001,
            "unit": "ratio",
            "extra": "current: 31090 ms, baseline: 31060 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 31090,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "b8e214c2cb9f18974e7f2ccbfa6c5570d8cb93cc",
          "message": "fix: electric_rabe lambda_off without the sign_sqrtg factor (#154)\n\n* fix: electric_rabe lambda_off without the sign_sqrtg factor\n\nlambda_off at Omega_hat = 0 had the opposite sign of rabe's Lambda_B; the\ngolden reference is flipped accordingly.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n(cherry picked from commit 12d30dbad9ec23b260e9873f1982edf5e5cbc592)\n\n* electric_rabe: drop unused sign_sqrtg import\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe record from a clean build of 5c2cdac\n\nThe previous file came from a build of another branch (634ce2c) and carried\nits attributes; the data is unchanged.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe record from a clean build of 4427a13\n\nSame as main's record (8 field lines) with lambda_off of opposite sign.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n---------\n\nCo-authored-by: Bot <bot@nt-b070.wlcli.tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: GeorgGrassler <100583655+GeorgGrassler@users.noreply.github.com>\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>",
          "timestamp": "2026-11-28T20:49:20Z",
          "tree_id": "2f809fda02c91e52adebabd710632263f0dc3652",
          "url": "https://github.com/itpplasma/rabe/commit/b8e214c2cb9f18974e7f2ccbfa6c5570d8cb93cc"
        },
        "date": 1795899693996,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9942,
            "unit": "ratio",
            "extra": "current: 31000 ms, baseline: 31180 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 31000,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "54fd18b0c7dc3bd838c13ac39253c24ca178f1df",
          "message": "use: normalized flux as surface label if nabla_s is not available (#157)\n\n* fix: NaN |grad s| for boozmn and chartmap input instead of an undefined value\n\nlibneo builds no metric on these routes and leaves sqrt_g_ss unassigned.\nrabe.x stops with a clear message; electric_rabe writes lambda_off per s\nwhen <|grad s|> is unknown and records the label in the output.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n(cherry picked from commit 1ec7f6090ed1c8215d8534803ba335cd2b9b9436)\n\n* fix: rabe gives coefficients per s when the field has no |grad s|\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n(cherry picked from commit 3e310717257c18fab1aec962179ec57b6446ae12)\n\n* radial_label in rabe_config instead of detecting a missing |grad s|\n\n'r' (default) needs <|grad s|> and stops if it is NaN or zero; 's' gives\nthe coefficients per s, as needed for boozmn and chartmap input.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* adjust: label logic\n\n* |grad s| only for fields that have it; radial label chosen automatically\n\ncompute_nabla_s is no longer part of field_t; boozer_field_t keeps it for\nVMEC input (has_nabla_s). <|grad s|> moves from the generic fieldline\nintegrals to calc_average_nabla_s in coefficients. radial_label is removed\nfrom rabe_config: coefficients are per effective radius r when the field\nhas |grad s|, otherwise per s; rabe.nc and electric_rabe.nc state which in\nthe global attribute radial_label.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* fix: split radial_label strings to respect the line length limit\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* r_eff factor from flock and field; skip_B_r instead of use_B_r_covariant\n\ncalc_gradient_scaling_factor_r_eff(flock, field, sign_sqrtg) computes\n<|grad s|> itself, so it stays a FlockOfFieldlines method in Python.\nwrite_flock no longer writes the removed integral_nabla_s_over_B_squared.\n\ninit_from_vmec takes skip_B_r (false if absent) instead of\nuse_B_r_covariant: f90wrap passes an absent optional logical as false,\nso Python ran without B_r and got |grad s| = 0. has_nabla_s follows\nuse_B_r, since libneo only builds sqrt(g^ss) with B_r.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* update: notation\n\n---------\n\nCo-authored-by: Bot <bot@nt-b070.wlcli.tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: GeorgGrassler <100583655+GeorgGrassler@users.noreply.github.com>\nCo-authored-by: GeorgGrassler <georg.grassler@tugraz.at>",
          "timestamp": "2026-11-29T13:09:03Z",
          "tree_id": "da690d31d8764c5c38c0e1a6e1a69cd890629c46",
          "url": "https://github.com/itpplasma/rabe/commit/54fd18b0c7dc3bd838c13ac39253c24ca178f1df"
        },
        "date": 1795958457646,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9976,
            "unit": "ratio",
            "extra": "current: 25380 ms, baseline: 25440 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 25380,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "aa05ded8b6e5317de1d2ba744b9e546969b01c3e",
          "message": "feat: electric_rabe optionally also with the incompressible E x B drift (DKES/MONKES) (#156)\n\n* feat: electric_drift = 'dkes' weights Omega_hat like DKES/MONKES\n\nDKES and MONKES use 1/<B^2> instead of 1/B^2 in the E x B drift, so their\nprecession along an orbit scales with int B^2 dtau/<B^2>. The orbit now\nalso integrates B^2 (ninth component), saved as an extra column. The\ndefault 'exact' path is unchanged (golden electric output identical).\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n(cherry picked from commit 1a40dee0c47f2f78860fcd4b76eb1b6c09b23460)\n\n* compute_flux_modes takes the electric drift; <B^2> for dkes from the flock\n\nThe app chooses the E x B drift weight: bounce time ('exact') or\nint B^2 dtau/<B^2> ('dkes'), with <B^2> from the surface averages of the\nflock instead of a separate 128x128 grid. bounce_integrals_t no longer\ncarries electric_weight, use_dkes_electric_drift is gone.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* calc_also_incompressible_exb instead of electric_drift = 'exact'|'dkes'\n\nlambda_off is always computed with the exact E x B drift. With\ncalc_also_incompressible_exb = .true. electric_rabe also writes\nlambda_off_incompressible and lambda_off_modes_incompressible with the\nincompressible E x B drift E x B/<B^2> used by DKES/MONKES.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe also with the incompressible E x B drift\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe record with lambda_off_incompressible from a clean build of fa45214\n\nlambda_off, lambda_off_modes and nu_star_crit are unchanged.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* update: notation\n\n* B_squared_bounce_time_weighted in m*T^2\n\nint B^2 dtau over the bounce, stored like bounce_time_weighted; converted\nfrom the orbit's cm and Gauss where it is stored, so the app divides by the\nflock's <B^2> in T^2 without a unit factor.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe record from a clean build of 92de525\n\nUnchanged up to the last digit of lambda_off_modes_incompressible.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n---------\n\nCo-authored-by: Bot <bot@nt-b070.wlcli.tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: Bot <bot@tug-swl-228-140.tugraz.at>\nCo-authored-by: GeorgGrassler <georg.grassler@tugraz.at>",
          "timestamp": "2026-11-29T15:09:39Z",
          "tree_id": "1316ea88867a50dc8af6795c8f8d9d12568e0eed",
          "url": "https://github.com/itpplasma/rabe/commit/aa05ded8b6e5317de1d2ba744b9e546969b01c3e"
        },
        "date": 1795965733845,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9939,
            "unit": "ratio",
            "extra": "current: 30770 ms, baseline: 30960 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 30770,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "a35614eea2126f8c6173469b87d45ae2f59be902",
          "message": "feat: electric_rabe takes and writes the collisionality grid as l_c (#159)\n\n* feat: electric_rabe takes and writes the collisionality grid as l_c\n\nThe result depends on the collisionality only through the collision length\nl_c = pi*R/(2*nu_star). nu_star needs a reference major radius R, which is a\nconvention (here VMEC Rmajor_p, while NEO-2 and DKES use the Boozer\nrmnc(0,0) of the innermost surface). With l_c the output is independent of it.\n\n- precession_config: either nu_star (as before, converted with the code's R)\n  or l_c [m]; giving both or none is an error\n- output: l_c(collisionality) and l_c_crit [m] in addition to nu_star,\n  nu_star_crit and R; for nu_star input lambda_off is bit-identical\n- golden test electric_l_c: the electric case with l_c input, compared to the\n  electric golden record\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* electric_rabe: l_c long_names within the line limit\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* l_c is the computed grid; nu_star and l_c_crit are converted for the output\n\nget_collision_lengths(R) returns the l_c input or converts the nu_star input;\nget_collision_length and get_collisionality convert between the two\nconventions (pi*R/(2*x)). The app keeps one l_c array instead of l_c_grid,\nnu_star_grid and the l_c_input alias. The round trip is checked in\ntest_read_namelist instead of the electric_l_c golden run.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe record with l_c and l_c_crit from a clean build of 319da5d\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* get_l_c_grid, nu_star_to_l_c, l_c_to_nu_star; id_l_c and n_l_c\n\nl_c is the mean free path; the functions say which direction they convert,\nthe collisionality index follows the l_c grid.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe record from a clean build of 32c5c76\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* update: notation\n\n* golden: electric_rabe record from a clean build of d6e562e\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n---------\n\nCo-authored-by: bot <bot@tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: Bot <bot@tug-swl-228-140.tugraz.at>\nCo-authored-by: GeorgGrassler <georg.grassler@tugraz.at>",
          "timestamp": "2026-11-29T16:15:30Z",
          "tree_id": "2ec7411c3d484284661970967fc5edaabb7da12e",
          "url": "https://github.com/itpplasma/rabe/commit/a35614eea2126f8c6173469b87d45ae2f59be902"
        },
        "date": 1795969661989,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.998,
            "unit": "ratio",
            "extra": "current: 30470 ms, baseline: 30530 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 30470,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "5284653cc7cdc1ca47d3d0fb745b613a7d3c6fb9",
          "message": "feat: electric_rabe writes upper limits of the precession frequency (#160)\n\n* feat: electric_rabe writes upper limits of the precession frequency\n\nOmega_hat d(g_off)/d(xi_0) is neglected against g_off during one bounce. With\nthe rms mode number of g_off over the field line label,\nm_rms = sqrt(sum m^2 P_m/sum P_m) = ||dg_off/dxi_0||/||g_off||, and the bounce\ntime tau_b v next to the trapped-passing boundary from the bounce integrals, the\nlabel drifts by less than 1/m_rms per bounce for Omega_hat < 1/(tau_b v m_rms),\nconverted to the poloidal convention of the input by |M iota - N|/nfp.\n\nNew outputs: g_off_m_rms and Omega_hat_limits per collisionality,\nOmega_hat_lowest_limit (valid for all collisionalities of the file).\nget_boundary_bounce_length is shared with get_max_valid_l_c.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* feat: electric_rabe writes the g_off modes without precession\n\ng_off_modes(collisionality, label_mode): sine coefficients of g_off over the\nfield line label, so that g_off_m_rms and the precession limits can be checked\nfrom the output.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* electric_rabe: precession limit within the line limit\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* get_boundary_bounce_time and get_max_valid_Omega_hat\n\nNamed like bounce_time_weighted and get_max_valid_l_c.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe record with the precession limits from a clean build of 0b28775\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* test_rms_mode_number uses not_same\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* test_rms_mode_number: only the single mode cases\n\nThe two-mode case restated the formula.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* update: notatoin\n\n* fix: get_boundary_bounce_time typo, line length\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n---------\n\nCo-authored-by: bot <bot@tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: Bot <bot@tug-swl-228-140.tugraz.at>\nCo-authored-by: GeorgGrassler <georg.grassler@tugraz.at>",
          "timestamp": "2026-11-29T17:40:45Z",
          "tree_id": "fbd5697d6e87cca3d40eef1db78f6913a1a9913a",
          "url": "https://github.com/itpplasma/rabe/commit/5284653cc7cdc1ca47d3d0fb745b613a7d3c6fb9"
        },
        "date": 1795974703487,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0037,
            "unit": "ratio",
            "extra": "current: 16149 ms, baseline: 16090 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 16149,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler@tugraz.at",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "georg.grassler@tugraz.at",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "distinct": true,
          "id": "cd6ecea019df39aa3ac767847af5d5c4b5baab49",
          "message": "fix: tolerances precession test\n\nThe actual error decrease is O(ln(ln(A_1))/ln(A_1)), as verified by the\nplotting comparison. Tollerances (proportionality constant fitted) are\ncalculated from A_1 directly.",
          "timestamp": "2026-11-29T20:35:05+01:00",
          "tree_id": "9d6468192f78df292807e4d21fa05acd24914050",
          "url": "https://github.com/itpplasma/rabe/commit/cd6ecea019df39aa3ac767847af5d5c4b5baab49"
        },
        "date": 1795981138825,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9971,
            "unit": "ratio",
            "extra": "current: 30880 ms, baseline: 30970 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 30880,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler@tugraz.at",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "committer": {
            "email": "georg.grassler@tugraz.at",
            "name": "GeorgGrassler",
            "username": "GeorgGrassler"
          },
          "distinct": true,
          "id": "4cca9e2a247ff75e169f50a92a25df69dbc04283",
          "message": "update: test M=1 case",
          "timestamp": "2026-12-04T13:23:52+01:00",
          "tree_id": "0c2227afbae7aa829ce755e3671e8b15074f548d",
          "url": "https://github.com/itpplasma/rabe/commit/4cca9e2a247ff75e169f50a92a25df69dbc04283"
        },
        "date": 1796387273497,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0168,
            "unit": "ratio",
            "extra": "current: 25370 ms, baseline: 24950 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 25370,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "albert@tugraz.at",
            "name": "Christopher Albert",
            "username": "krystophny"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "59da519d58179bab12e9ddfb19e84c1281141d05",
          "message": "Let calc_average_nabla_s take any field_t (fixes the test/internal build) (#161)\n\n* Move has_nabla_s and compute_nabla_s into field_t; calc_average_nabla_s takes any field\n\n* Document electric_rabe (#163)\n\n* Document electric_rabe: input, cache file, output and validity limits\n\n* update: Readme\n\n---------\n\nCo-authored-by: GeorgGrassler <100583655+GeorgGrassler@users.noreply.github.com>\n\n* Pin test/internal to the merge of rabe_internal!2\n\n---------\n\nCo-authored-by: GeorgGrassler <100583655+GeorgGrassler@users.noreply.github.com>",
          "timestamp": "2026-12-15T13:47:54Z",
          "tree_id": "944e0347fee5d2f075df0caa24353331e651ed83",
          "url": "https://github.com/itpplasma/rabe/commit/59da519d58179bab12e9ddfb19e84c1281141d05"
        },
        "date": 1797343146946,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0055,
            "unit": "ratio",
            "extra": "current: 25400 ms, baseline: 25260 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 25400,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "albert@tugraz.at",
            "name": "Christopher Albert",
            "username": "krystophny"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "61621e0c32a8431af723066eaf06758fccdec876",
          "message": "Zero the round-off residue of 1 - B*eta at a turning point (#162)",
          "timestamp": "2026-12-15T14:33:05Z",
          "tree_id": "739a0347567f51eef1fb7c647c4e6a172e245272",
          "url": "https://github.com/itpplasma/rabe/commit/61621e0c32a8431af723066eaf06758fccdec876"
        },
        "date": 1797345835616,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0043,
            "unit": "ratio",
            "extra": "current: 25610 ms, baseline: 25500 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 25610,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "albert@tugraz.at",
            "name": "Christopher Albert",
            "username": "krystophny"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "062dc9dd5c079f57daf171864019daaea7b41bdd",
          "message": "Pin libneo to af9da0d and fix the tests and flang build (#165)\n\n* Initialise xi_0 in the fieldline test and print restart errors as one record\n\ntest_integration_along_fieldline read the uninitialised xi_0 of its field\nline; with libneo 9f7e77f the CI runner found 999 maxima at 6.5e160 instead\nof 2. The restart mismatch message was list-directed, which flang wraps\nbefore the text TestSavedBounceIntegralsMismatch looks for.\n\n* Link myplot_lib where test_find_turning_points uses it\n\nflang resolves module files only through the targets a test links;\ngfortran found myplot_module.mod by accident.\n\n* Pin libneo to af9da0d with the legacy Boozer construction and build with flang",
          "timestamp": "2026-12-16T18:20:32Z",
          "tree_id": "11178bde5cd720dfb10a5ada03414ca74cf1924a",
          "url": "https://github.com/itpplasma/rabe/commit/062dc9dd5c079f57daf171864019daaea7b41bdd"
        },
        "date": 1797445929055,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9972,
            "unit": "ratio",
            "extra": "current: 31600 ms, baseline: 31690 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 31600,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "albert@tugraz.at",
            "name": "Christopher Albert",
            "username": "krystophny"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "8bc6bd913f66364b7b31b7dcb09826b9e12fbeea",
          "message": "Declare the origin check as (M_pol, N_tor) and count spline intervals in the accuracy bound (#124)\n\n* Preserve helicity arguments and count spline intervals in accuracy bounds\n\n* Declare the origin check as (M_pol, N_tor) and test it with QA helicity\n\nRestores the intended argument order in the declaration instead of\nnaming the arguments at the call. The QA case in test_check_field_origin\nfails when M_pol and N_tor are exchanged, which the existing M_pol =\nN_tor cases cannot detect. It replaces the separate field-line test.",
          "timestamp": "2026-12-16T18:17:35Z",
          "tree_id": "c71ff3cd8c26951d2c3057ef6b27828d8f5f29de",
          "url": "https://github.com/itpplasma/rabe/commit/8bc6bd913f66364b7b31b7dcb09826b9e12fbeea"
        },
        "date": 1797446218815,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0007,
            "unit": "ratio",
            "extra": "current: 29480 ms, baseline: 29460 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 29480,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "86ddef8a29182c7c6c897d03c1f88d5377a379d9",
          "message": "ci: wheels build again (macos-15, OpenBLAS, f90wrap-readable interface) (#166)\n\n* ci: build macOS wheels on macos-15\n\nThe macos-14 runner image is no longer supported ('macos-14-arm64-us-default'\nis not supported), so the macOS job was cancelled after 1 s and the weekly\nwheel workflow never completed.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* ci: install OpenBLAS in the manylinux wheel build\n\nlibneo af9da0d (#165) needs BLAS and LAPACK, which the manylinux_2_28\nimage lacks: CMake stopped with 'Could NOT find BLAS'.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* fix: example_fourier passes n_grid_in, renamed in #117\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* fix: evaluate's interface is abstract, so f90wrap wraps field_3D_t as a class\n\nSince #161, field_t has a concrete compute_nabla_s, which f90wrap copies\nonto every child of the abstract field_t. Its copy for field_3D_t was\ndeclared through a pointer to field_3D_t but called through %p%obj%, so\nthe Python bindings did not compile. f90wrap boxes a type in obj only if\nit finds it as class(...) somewhere; the only class(field_3D_t) sits in\nthe interface of the deferred evaluate, and f90wrap reads class(...)\narguments in an abstract interface but not in a plain interface block.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n---------\n\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>",
          "timestamp": "2026-12-28T20:51:12Z",
          "tree_id": "c5302fb74aac0c7bda6c652b22e57b2d805b06ed",
          "url": "https://github.com/itpplasma/rabe/commit/86ddef8a29182c7c6c897d03c1f88d5377a379d9"
        },
        "date": 1798491992124,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9945,
            "unit": "ratio",
            "extra": "current: 30730 ms, baseline: 30900 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 30730,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "9b2cd2bd397595d57da89a5b3493678a167a5de4",
          "message": "ci: one issue while the scheduled wheel build fails (#167)\n\nOpened on the first failed (or cancelled) scheduled or release run and\nassigned, commented on by later failures, closed by the next green run.\nCancelled jobs count, as a macOS job that no runner picks up ends as\ncancelled, which is how the build went unnoticed since November.\n\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>",
          "timestamp": "2026-12-28T21:13:25Z",
          "tree_id": "8c465b9cd451cbea77bc8ee25ece86332cac615a",
          "url": "https://github.com/itpplasma/rabe/commit/9b2cd2bd397595d57da89a5b3493678a167a5de4"
        },
        "date": 1798493182711,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9948,
            "unit": "ratio",
            "extra": "current: 30840 ms, baseline: 31000 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 30840,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "e8226280a442b11230b079f1e3509ec4629b2a15",
          "message": "ci: release PDF converts the SVG docs badge (#168)\n\npandoc needs rsvg-convert to turn the shields.io badge into something\npdflatex can include; without it the PDF fails with 'Unknown graphics\nextension: .svg' (v2026.05.26 and v2026.12.28).\n\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>",
          "timestamp": "2026-12-29T14:08:06Z",
          "tree_id": "64926f07f86acd8652a2df486d6c2a35676d6fb0",
          "url": "https://github.com/itpplasma/rabe/commit/e8226280a442b11230b079f1e3509ec4629b2a15"
        },
        "date": 1798554078206,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9912,
            "unit": "ratio",
            "extra": "current: 30450 ms, baseline: 30720 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 30450,
            "unit": "ms"
          }
        ]
      }
    ]
  }
}