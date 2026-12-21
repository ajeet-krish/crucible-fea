class CrucibleFea < Formula
  desc "Verification-first, agent-native C++20 finite element solver"
  homepage "https://github.com/ajeet-krish/crucible-fea"
  version "1.0.0"
  license "MIT"

  on_macos do
    on_arm do
      url "https://github.com/ajeet-krish/crucible-fea/releases/download/v#{version}/crucible-v#{version}-darwin-arm64.tar.gz"
      sha256 "REPLACE_WITH_DARWIN_ARM64_SHA256"
    end
  end

  on_linux do
    on_arm do
      url "https://github.com/ajeet-krish/crucible-fea/releases/download/v#{version}/crucible-v#{version}-linux-arm64.tar.gz"
      sha256 "REPLACE_WITH_LINUX_ARM64_SHA256"
    end
    on_intel do
      url "https://github.com/ajeet-krish/crucible-fea/releases/download/v#{version}/crucible-v#{version}-linux-x86_64.tar.gz"
      sha256 "REPLACE_WITH_LINUX_X86_64_SHA256"
    end
  end

  depends_on "libomp" if OS.mac?

  def install
    bin.install "bin/crucible"
    pkgshare.install "SKILL.md", "LICENSE", "README.md", "schema"
  end

  def caveats
    <<~EOS
      For STEP CAD-to-mesh workflows, install Gmsh and anvil-mesh:
        brew install gmsh
        brew install ajeet-krish/tap/anvil-mesh
    EOS
  end

  test do
    assert_match "\"name\":\"crucible\"", shell_output("#{bin}/crucible version")
  end
end
